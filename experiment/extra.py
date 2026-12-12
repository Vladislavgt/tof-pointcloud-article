"""Batch HILO experiment with observation-specific pairing and object-level summaries."""
import argparse
from collections import defaultdict
import csv
import platform
from pathlib import Path
import time

import numpy as np
import PIL
from PIL import Image
import scipy
from scipy.spatial import QhullError

import protocol_core as core
from hilo import IDENTITY, NEW, approval, asset_paths, ident, latest, manifest, meta, rgb_path, sha, write_json

CONFIGURATIONS = (('hull', 'full'), ('hull', 'q01_q99'), ('pca', 'full'), ('pca', 'q01_q99'))
OBS = (*IDENTITY, 'observation_id')
SETTING = ('axes', 'extent', 'level', 'contrast', 'metric')
MEASURES = ('L', 'W', 'H', 'ref_L', 'ref_W', 'ref_H', 'dL', 'dW', 'dH',
            'abs_L', 'abs_W', 'abs_H', 'max_abs_mm')
RAW = (*OBS, 'stratum', 'partial_occlusion', 'axes', 'extent', 'level', 'seed',
       'condition', 'n_base', 'fp', 'fn', 'iou', 'fp_median_distance_mm', *MEASURES)
PAIR = (*OBS, *SETTING, 'seed', 'partial_occlusion', 'control', 'test', 'delta', 'iou', 'fp', 'fn')
CONTRASTS = (('fp_near', 'fp_far', 'max_abs_mm'), ('fn_interior', 'fn_edge', 'dL'))


def write_csv(path, fields, entries):
    with path.open('x', encoding='utf-8', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader()
        writer.writerows(entries)


def cleaned_mask(shape, yx):
    mask = np.zeros(shape, dtype=bool)
    mask[tuple(yx.T)] = True
    return mask


def overlay(rgb, mask):
    image = np.asarray(rgb.convert('RGB')).copy()
    image[mask] = (.65 * image[mask] + .35 * np.array([12, 204, 105])).astype('uint8')
    return Image.fromarray(image)


def validate_polygons(record, shape):
    def validate(polygon):
        if not isinstance(polygon, list) or len(polygon) < 3:
            raise ValueError('Each polygon needs at least three vertices')
        coords = np.asarray(polygon)
        if (coords.shape != (len(polygon), 2) or coords.dtype.kind not in 'iu'
                or (coords < 0).any() or (coords >= [shape[1], shape[0]]).any()
                or len({tuple(point) for point in coords}) != len(coords)):
            raise ValueError('Invalid, repeated or out-of-image polygon vertices')
        try:
            if core.ConvexHull(coords).volume < 1:
                raise ValueError('Degenerate polygon')
        except QhullError as error:
            raise ValueError('Degenerate polygon') from error
    validate(record['polygon'])
    for hole in record.get('holes', []):
        validate(hole)


def measure(root, entry, record):
    scene, table, world, valid = core.inputs(root, entry)
    with Image.open(rgb_path(root, entry)) as image:
        rgb = image.convert('RGB')
    if rgb.size != valid.shape[::-1]:
        raise ValueError('Registered RGB/depth shape mismatch')
    validate_polygons(record, valid.shape)
    prepared = core.prepare(record, world, valid)
    base, yx, _, table_z, _, interior, _, _, fp, _ = prepared
    inferred = []
    height_counts = {}
    for level, seed, condition, cloud, nfp, nfn, distance, locations in core.sample(prepared):
        if nfp:
            heights = np.floor((world[tuple(locations.T)][:, 2] - table_z) / core.C['fpHeightBinWidthMm'])
            counts = [int((heights == b).sum()) for b in core.C['fpHeightBins']]
            height_counts[(level, seed, condition)] = counts
            if sum(counts) != nfp or len(np.unique(locations, axis=0)) != nfp:
                raise ValueError('FP count, uniqueness or height-bin invariant failed')
        elif nfn and (len(cloud) != len(base) - nfn or len(np.unique(locations, axis=0)) != nfn):
            raise ValueError('FN count or uniqueness invariant failed')
        bases = core.bases(cloud, core.C['pcaRadialKeepQuantile'])
        for axes, extent in CONFIGURATIONS:
            estimate = core.estimate(cloud, bases[axes], extent, core.C['estimatorQuantiles'])
            inferred.append((level, seed, condition, nfp, nfn, distance, axes, extent, estimate))
    for (level, seed, condition), counts in height_counts.items():
        if condition == 'fp_near' and counts != height_counts.get((level, seed, 'fp_far')):
            raise ValueError('FP conditions use different height quotas')
    # References enter only after the measurements and perturbations are fixed.
    reference = core.reference(root, entry, scene, table)
    frame = dict(**meta(entry), stratum=entry['stratum'], partial_occlusion=record['occlusion_percent'] > 0)
    raw = []
    for level, seed, condition, nfp, nfn, distance, axes, extent, estimate in inferred:
        err = estimate - reference
        measures = [*estimate, *reference, *err, *abs(err), max(abs(err))]
        raw.append(dict(**frame, axes=axes, extent=extent, level=level, seed=seed,
                        condition=condition, n_base=len(base), fp=nfp, fn=nfn,
                        iou=(len(base)-nfn)/(len(base)+nfp), fp_median_distance_mm=distance,
                        **dict(zip(MEASURES, map(float, measures)))))
    full_mask = cleaned_mask(valid.shape, yx)
    qc = dict(n_base=len(base), table_z_mm=table_z, n_valid_depth=int(valid.sum()),
              fp_capacity=sum(min(map(len, bins)) for bins in fp.values()),
              fn_capacity=len(interior), reference_mm=reference.tolist(),
              levels={str(level): dict(points_requested=int(level*len(base)),
                                      fp_possible=(level, 0, 'fp_near') in height_counts,
                                      fn_possible=int(level*len(base)) <= len(interior))
                      for level in core.C['levels']})
    return raw, qc, rgb, full_mask


def paired(raw):
    fields = (*OBS, 'axes', 'extent', 'level')
    key = lambda r: tuple(r[k] for k in fields)
    lookup = {(*key(r), r['seed'], r['condition']): r for r in raw}
    if len(lookup) != len(raw):
        raise ValueError('Duplicate raw measurement key')
    units = {(*key(r)[:-1], level) for r in raw for level in core.C['levels']}
    pairs, missing = [], []
    for unit in sorted(units):
        settings = dict(zip(fields, unit))
        for control, test, metric in CONTRASTS:
            for seed in core.C['seeds']:
                a = lookup.get((*unit, seed, control))
                b = lookup.get((*unit, -1 if test == 'fn_edge' else seed, test))
                common = dict(**settings, seed=seed, contrast=f'{test}-{control}', metric=metric)
                if a is None or b is None:
                    missing.append(dict(**common, reason='frozen perturbation capacity'))
                    continue
                checks = ('fp', 'fn', 'iou', 'n_base', 'partial_occlusion')
                if any(a[x] != b[x] for x in checks):
                    raise ValueError('Unmatched perturbation magnitude or observation metadata')
                if a['fp'] and not (4 <= a['fp_median_distance_mm'] <= 25 and
                                    45 <= b['fp_median_distance_mm'] <= 90):
                    raise ValueError('FP distance band invariant failed')
                pairs.append(dict(**common, control=a[metric], test=b[metric], delta=b[metric]-a[metric],
                                  **{k: a[k] for k in ('partial_occlusion', 'iou', 'fp', 'fn')}))
    return pairs, missing


def groups(rows, fields):
    bucket = defaultdict(list)
    for row in rows:
        bucket[tuple(row[k] for k in fields)].append(row)
    for key, group in sorted(bucket.items()):
        yield dict(zip(fields, key)), group


def observation_stats(pairs):
    dims = (*OBS, *SETTING, 'partial_occlusion')
    return [dict(**k, n_paired=len(g), median_delta_mm=float(np.median([r['delta'] for r in g])))
            for k, g in groups(pairs, dims)]


def cohorts(obj):
    if obj == 'F315':
        return ['F315']
    return ['strict', 'new_six'] if obj in NEW else ['strict']


def object_stats(observations, setting, value):
    members = [dict(**r, cohort=cohort, subset=subset) for r in observations
               for cohort in cohorts(r['object'])
               for subset in (('all',) if r['partial_occlusion'] else ('all', 'unoccluded'))]
    dims = ('cohort', 'subset', 'object', *setting)
    return [dict(**k, n_observations=len(g), **{value: float(np.median([r[value] for r in g]))})
            for k, g in groups(members, dims)]


def summary(objects, setting, value):
    dims = ('cohort', 'subset', *setting)
    result = []
    for k, group in groups(objects, dims):
        values = [r[value] for r in group]
        result.append(dict(**k, n_objects=len(group), n_observations=sum(r['n_observations'] for r in group),
                           median_mm=float(np.median(values)), min_mm=min(values), max_mm=max(values)))
    return result


def batch(root, entries, annotations, out):
    raw, qc = [], []
    out.mkdir(parents=True, exist_ok=False)
    (out / 'masks').mkdir()
    (out / 'annotation_snapshot').mkdir()
    for entry in entries:
        name = ident(entry)
        stamp = time.perf_counter()
        log = dict(**meta(entry), stratum=entry['stratum'])
        try:
            path, record = latest(annotations, entry)
            if record is None:
                log.update(status='pending_annotation')
            else:
                log.update(annotation_sha256=sha(path), revision=path.parent.name,
                           occlusion_percent=record.get('occlusion_percent'), annotation_seconds=record.get('elapsed_seconds'))
                write_json(out / 'annotation_snapshot' / f'{name}.json', record)
                if record['status'] != 'approved':
                    log.update(status=record['status'], reason=record.get('notes', ''))
                elif not approval(record):
                    log.update(status='invalid_annotation', reason='missing visual QC or draft review')
                else:
                    rows, check, rgb, mask = measure(root, entry, record)
                    hashes = {p.relative_to(root).as_posix(): sha(p) for p in asset_paths(root, entry)}
                    Image.fromarray(mask.astype('uint8') * 255).save(out / 'masks' / f'{name}.png')
                    overlay(rgb, mask).save(out / 'masks' / f'{name}__overlay.png')
                    log.update(status='measured', **check, input_sha256=hashes)
                    raw.extend(rows)
        except (FileNotFoundError, ValueError, KeyError, QhullError) as error:
            log.update(status='not_measured', reason=f'{type(error).__name__}: {error}')
        log['pipeline_seconds'] = round(time.perf_counter()-stamp, 4)
        qc.append(log)
        print(name, log['status'], flush=True)
    pairs, missing = paired(raw)
    observations = observation_stats(pairs)
    by_object = object_stats(observations, SETTING, 'median_delta_mm')
    contrasts = summary(by_object, SETTING, 'median_delta_mm')
    clean = [r for r in raw if r['condition'] == 'clean']
    clean_dims = ('axes', 'extent', 'clean_metric')
    clean_values = [dict(**{k: r[k] for k in (*OBS, 'partial_occlusion', 'axes', 'extent')},
                         clean_metric=metric, value_mm=r[metric])
                    for r in clean for metric in ('dL', 'dW', 'dH', 'abs_L', 'abs_W', 'abs_H', 'max_abs_mm')]
    clean_objects = object_stats(clean_values, clean_dims, 'value_mm')
    write_csv(out/'raw.csv', RAW, raw)
    write_csv(out/'clean.csv', RAW, clean)
    write_csv(out/'pairs.csv', PAIR, pairs)
    write_csv(out/'by_observation.csv', (*OBS, *SETTING, 'partial_occlusion', 'n_paired', 'median_delta_mm'), observations)
    for filename, setting, value, per_object, total in (
            ('', SETTING, 'median_delta_mm', by_object, contrasts),
            ('clean_', clean_dims, 'value_mm', clean_objects, summary(clean_objects, clean_dims, 'value_mm'))):
        write_csv(out/f'{filename}by_object.csv', ('cohort', 'subset', 'object', *setting, 'n_observations', value), per_object)
        write_csv(out/f'{filename}summary.csv',
                  ('cohort', 'subset', *setting, 'n_objects', 'n_observations', 'median_mm', 'min_mm', 'max_mm'), total)
    write_json(out/'qc.json', dict(frames=qc, unavailable_pairs=missing,
                                  library_versions=dict(python=platform.python_version(), numpy=np.__version__,
                                                        scipy=scipy.__version__, pillow=PIL.__version__),
                                  config=core.C, raw_rows=len(raw), paired_rows=len(pairs)))
    return qc


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('root', 'manifest', 'annotations', 'out'):
        parser.add_argument(f'--{name}', required=True, type=Path)
    args = parser.parse_args()
    root, annotations, out = (p.resolve() for p in (args.root, args.annotations, args.out))
    if any(parent == out or parent in out.parents for parent in (root, annotations)):
        parser.error('output must be separate from inputs and annotations')
    if any((p/'frozen.sha256').exists() or (p/'extra_protocol.json').exists()
           for p in (out, *out.parents)):
        parser.error('output must be outside historical series')
    qc = batch(root, manifest(args.manifest), annotations, out)
    print(f'{sum(x["status"] == "measured" for x in qc)}/{len(qc)} measured; see qc.json')
    return int(any(x['status'] != 'measured' for x in qc))


if __name__ == '__main__':
    raise SystemExit(main())
