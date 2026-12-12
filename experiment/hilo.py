"""Observation identities and immutable annotation revisions."""
import csv
import hashlib
import json
import re
import uuid
from datetime import datetime, timezone
from pathlib import Path

HERE = Path(__file__).resolve().parent
PLANS = HERE / 'plans'
IDENTITY = ('object', 'scene', 'frame')
NEW = frozenset(('T100', 'F008', 'O002', 'F006', 'F017', 'O006'))
STRICT = NEW | {'C225', 'F001', 'O009'}
OBJECTS = STRICT | {'F315'}
PATTERNS = (r'[A-Z][0-9]{3}', r'scene_[0-9]+_s[0-9]+_c[12]', r'arc[0-7]_image[0-9]+')
CHECKS = ('identity_verified', 'separable_outline', 'top_and_side_visible', 'unclipped')
HISTORICAL = ('HILO_main_series/sample.json',
              'HILO_publication_materials/additional/extra_protocol.json',
              'HILO_scale_O009/extension/extra_protocol.json')


def read_json(path):
    return json.loads(Path(path).read_text(encoding='utf-8-sig'))


def write_json(path, value):
    with Path(path).open('x', encoding='utf-8') as stream:
        json.dump(value, stream, ensure_ascii=False, indent=2, allow_nan=False)
        stream.write('\n')


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def key(entry):
    result = tuple(entry[name] for name in IDENTITY)
    if any(not isinstance(v, str) or not re.fullmatch(p, v) for p, v in zip(PATTERNS, result)):
        raise ValueError(f'Invalid observation identity: {result!r}')
    return result


def ident(entry):
    return '__'.join(key(entry))


def meta(entry):
    return dict(zip(IDENTITY, key(entry)), observation_id=ident(entry))


def unique(entries):
    result = {}
    for entry in entries:
        name = key(entry)
        if name in result:
            raise ValueError(f'Duplicate observation: {ident(entry)}')
        result[name] = entry
    return result


def manifest(path, *, restricted=True):
    with Path(path).open(encoding='utf-8-sig', newline='') as stream:
        entries = list(csv.DictReader(stream))
    if not entries:
        raise ValueError('Empty observation list')
    unique(entries)
    if restricted:
        for entry in entries:
            obj, _, _ = key(entry)
            expected = 'strict' if obj in STRICT else 'legacy_original_only'
            if obj not in OBJECTS or entry.get('stratum') != expected:
                raise ValueError(f'Unknown object or inconsistent stratum: {ident(entry)}')
    return entries


def rgb_path(root, entry):
    _, scene, frame = key(entry)
    return root / 'HILO_Scenes' / scene / 'rgb_undistorted' / f'{frame}.png'


def depth_path(root, entry):
    _, scene, frame = key(entry)
    return root / 'HILO_Scenes' / scene / 'depth_undistorted' / f'{frame}.png'


def asset_paths(root, entry, geometry=True):
    obj, scene, frame = key(entry)
    scenes = root / 'HILO_Scenes'
    files = [rgb_path(root, entry), depth_path(root, entry),
             scenes / ('cam_params_arc0123.json' if int(frame[3]) < 4 else 'cam_params_arc4567.json'),
             scenes / scene / 'camera_poses.json', scenes / scene / 'arc0_image7_wrt_table.json']
    if geometry:
        files += [scenes / scene / 'object_pose_wrt_arc0_image7.json',
                  root / 'HILO_Objects' / 'simplified' / f'{obj}_simplified.obj']
    return files


def historical(source):
    catalogs = []
    for relative in HISTORICAL:
        data = read_json(source / relative)
        catalogs.extend(data if isinstance(data, list) else data['sample'])
    return unique(catalogs)


def latest(annotation_root, entry):
    parent = annotation_root / ident(entry)
    paths = sorted(parent.glob('*/annotation.json'))
    if not paths:
        return None, None
    path = paths[-1]
    record = read_json(path)
    if key(record) != key(entry) or record.get('observation_id') != ident(entry):
        raise ValueError(f'Annotation identity mismatch: {path}')
    return path, record


def approval(record):
    percent = record.get('occlusion_percent')
    return (all(record.get(name) is True for name in CHECKS)
            and type(percent) in (int, float) and 0 <= percent <= 35
            and (record.get('transfer_source') is None or record.get('reviewed_transfer') is True))


def save_revision(root, entry, **record):
    status = record.get('status')
    if status not in ('draft', 'approved', 'rejected'):
        raise ValueError('Unknown annotation status')
    if status == 'approved' and not approval(record):
        raise ValueError('Approval requires visible top and side, verified identity and outline, no clipping, ≤35% occlusion and review of any transfer')
    if status == 'rejected' and not record.get('notes', '').strip():
        raise ValueError('Provide a reason for rejection')
    now = datetime.now(timezone.utc)
    rev = now.strftime('%Y%m%dT%H%M%S%fZ') + '-' + uuid.uuid4().hex[:12]
    parent = root / ident(entry)
    temporary = root / '.pending' / rev
    temporary.mkdir(parents=True)
    path = temporary / 'annotation.json'
    write_json(path, dict(**record, **meta(entry), created_utc=now.isoformat()))
    parent.mkdir(parents=True, exist_ok=True)
    destination = parent / rev
    temporary.rename(destination)
    return destination / path.name
