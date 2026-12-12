"""Frozen single-view HILO algorithms, adapted to accept exclusions and reuse prepared masks."""
import json
from pathlib import Path
import numpy as np
from PIL import Image,ImageDraw
from scipy.ndimage import binary_dilation,label
from scipy.spatial import cKDTree,ConvexHull
P=Path(__file__).resolve().parent
read=lambda x:json.loads(x.read_text(encoding='utf-8'))
C=read(P/'config.json')

def norm(a):return np.linalg.norm(a,axis=-1)
def apply(v,t):return v@t[:3,:3].T+t[:3,3]
def area_mask(shape,p):
 im=Image.new('1',shape[::-1]);ImageDraw.Draw(im).polygon(p,fill=1)
 return np.array(im)
def dimensions(v,method):
 xy=v[:,:2]
 if method=='full':
  h=xy[ConvexHull(xy).vertices]
  e=np.roll(h,-1,axis=0)-h
  e=e/norm(e)[:,None]
  a=np.ptp(h@e.T,axis=0);b=np.ptp(h@np.stack([-e[:,1],e[:,0]]),axis=0)
  k=np.argmin(a*b)
  return np.array([max(a[k],b[k]),min(a[k],b[k]),np.ptp(v[:,2])])
 center=np.median(xy,axis=0)
 # Infer both horizontal axes from this very input, keeping the central 90% by radius.
 radius=norm(xy-center)
 core=xy[radius<=np.quantile(radius,C['pcaRadialKeepQuantile'])]
 _,_,axes=np.linalg.svd(core-core.mean(axis=0),full_matrices=False)
 q=np.quantile(np.c_[xy@axes.T,v[:,2]],C['estimatorQuantiles'],axis=0)
 s=np.diff(q,axis=0)[0]
 return np.array([max(s[0],s[1]),min(s[0],s[1]),s[2]])

def camera(root,entry):
 src=root/'HILO_Scenes';s=src/entry['scene'];f=entry['frame']
 K=np.asarray(read(src/('cam_params_arc0123.json' if int(f[3])<4 else 'cam_params_arc4567.json'))['depth_K'])
 table=np.asarray(read(s/'arc0_image7_wrt_table.json'))
 t=table@np.asarray(read(s/'camera_poses.json')[f])
 check_transform(table)
 check_transform(t)
 if K.shape != (3,3) or not np.isfinite(K).all() or min(K[0,0],K[1,1]) <= 0:
  raise ValueError('invalid depth intrinsics')
 if not np.allclose(K[[0,1],[1,0]],0) or not np.allclose(K[2],[0,0,1]):
  raise ValueError('unsupported depth intrinsics')
 return s,table,t,K

def check_transform(t):
 if t.shape != (4,4) or not np.isfinite(t).all() or not np.allclose(t[3],[0,0,0,1]):
  raise ValueError('invalid homogeneous transform')
 R=t[:3,:3]
 if not np.allclose(R@R.T,np.eye(3),atol=.002) or not np.isclose(np.linalg.det(R),1,atol=.002):
  raise ValueError('invalid rotation')

def depth(root,entry):
 s=root/'HILO_Scenes'/entry['scene']; f=entry['frame']
 with Image.open(s/'depth_undistorted'/f'{f}.png') as image:
  z=np.asarray(image,dtype=float)
 if z.ndim != 2:
  raise ValueError('depth PNG must be single-channel')
 valid=(z>0)&np.isfinite(z)
 if not valid.any() or not 400<=np.median(z[valid])<=2000:
  raise ValueError('depth scale inconsistent with mm')
 return z,valid

def inputs(root,entry):
 s,table,t,K=camera(root,entry)
 z,valid=depth(root,entry)
 v,u=np.indices(z.shape)
 w=apply(z[...,None]*np.stack(((u-K[0,2])/K[0,0],(v-K[1,2])/K[1,1],np.ones(z.shape)),axis=-1),t)
 return s,table,w,valid

def reference(root,entry,s,table):
 mesh=root/'HILO_Objects/simplified'/f"{entry['object']}_simplified.obj"
 pts=np.array([line.split()[1:4] for line in mesh.read_text().splitlines() if line.startswith('v ')],dtype=float)
 if len(pts)<500:raise ValueError('mesh too sparse')
 matches=[x for x in read(s/'object_pose_wrt_arc0_image7.json') if x['Model']==entry['object']]
 if len(matches)!=1 or not np.isfinite(pts).all():
  raise ValueError('missing or ambiguous independent reference')
 pose=np.asarray(matches[0]['trans'])
 check_transform(pose)
 return dimensions(apply(pts,table@pose),'full')

def prepare(e,w,valid):
 poly=area_mask(valid.shape,[tuple(x) for x in e['polygon']])
 support=binary_dilation(poly,iterations=26)&~binary_dilation(poly,iterations=4)&valid&(abs(w[:,:,2])<=25)
 if support.sum()<100:raise ValueError('fewer than 100 table points near outline')
 tz=float(np.median(w[support,2]))
 sel=poly&valid&(w[:,:,2]>tz+C['aboveLocalTableMm'])
 for hole in e.get('holes', []):
  sel &= ~area_mask(valid.shape, [tuple(x) for x in hole])
 ids,_=label(sel); sizes=np.bincount(ids.ravel());sizes[0]=0
 yx=np.argwhere(ids==sizes.argmax()) if sizes.max()>0 else np.empty((0,2),int)
 q=w[tuple(yx.T)]
 k=C['baseK']
 if len(q)<C['baseMinPoints']:raise ValueError('fewer than 500 connected points before cleaning')
 d=cKDTree(q).query(q,k=k+1)[0][:,1:].mean(1)
 keep=d<=C['baseMaxMeanNeighborMm'];q=q[keep];yx=yx[keep]
 if len(q)<C['baseMinPoints']:raise ValueError('fewer than 500 supported points')
 center=np.median(q[:,:2],axis=0);rad=norm(q[:,:2]-center)
 core=q[rad<=np.quantile(rad,C['pcaRadialKeepQuantile']),:2]
 _,_,axes=np.linalg.svd(core-core.mean(axis=0),full_matrices=False)
 g=(q[:,:2]-center)@axes.T
 lo,hi=np.quantile(g,[.01,.99],axis=0)
 if hi[0]-lo[0]<hi[1]-lo[1]:
  axes=axes[::-1];g=g[:,::-1];lo=lo[::-1];hi=hi[::-1]
 # Resolve arbitrary PCA sign using positive alignment with world x (or y if degenerate).
 if axes[0,np.argmax(abs(axes[0]))]<0:
  axes[0]*=-1;g[:,0]*=-1;lo[0],hi[0]=-hi[0],-lo[0]
 interior=np.flatnonzero(np.all((g>lo+.2*(hi-lo))&(g<hi-.2*(hi-lo)),axis=1))
 exterior=np.argwhere(valid&~binary_dilation(poly,iterations=3))
 p=w[tuple(exterior.T)]
 hbin=np.floor((p[:,2]-tz)/C['fpHeightBinWidthMm']).astype(int)
 b=(p[:,:2]-center)@axes.T
 distance=norm(np.maximum(np.maximum(lo-b,b-hi),0))
 fp={}
 for z in C['fpHeightBins']:
  fp[z]=tuple(np.flatnonzero((hbin==z)&(distance>=a)&(distance<=b)) for a,b in (C['fpNearMm'],C['fpFarMm']))
 return q,yx,poly,tz,g,interior,p,exterior,fp,distance

def sample(prepared):
 q,yx,poly,tz,g,interior,p,px,fp,dist=prepared
 yield 0,-1,'clean',q,0,0,None,np.empty((0,2),int)
 total=sum(min(map(len,ab)) for ab in fp.values())
 for frac in C['levels']:
  n=int(frac*len(q))
  if n<1:continue
  if len(interior)>=n:
   edge=np.argsort(-g[:,0],kind='stable')[:n]
   yield frac,-1,'fn_edge',np.delete(q,edge,axis=0),0,n,None,yx[edge]
  for seed in C['seeds']:
   rng=np.random.default_rng(seed)
   if n<=len(interior):
    sel=rng.choice(interior,n,replace=False)
    yield frac,seed,'fn_interior',np.delete(q,sel,axis=0),0,n,None,yx[sel]
   if n>total:continue
   # Fixed 10-mm height quota inside each pair.
   near,far=[],[]
   for k in rng.permutation(list(fp)):
    a,b=fp[k];nk=min(len(a),len(b),n-len(near))
    near.extend(rng.choice(a,nk,replace=False));far.extend(rng.choice(b,nk,replace=False))
   for cond,ix in [('fp_near',near),('fp_far',far)]:
    assert len(ix)==n
    yield frac,seed,cond,np.vstack([q,p[ix]]),n,0,float(np.median(dist[ix])),px[ix]

def bases(v,q):
 xy=v[:,:2]
 h=xy[ConvexHull(xy).vertices]
 e=np.roll(h,-1,axis=0)-h
 e=e/np.linalg.norm(e,axis=1)[:,None]
 t=np.c_[-e[:,1],e[:,0]]
 k=np.argmin(np.ptp(h@e.T,axis=0)*np.ptp(h@t.T,axis=0))
 A=np.stack((e[k],t[k]))
 med=np.median(xy,axis=0)
 r=np.linalg.norm(xy-med,axis=1)
 core=xy[r<=np.quantile(r,q)]
 _,_,B=np.linalg.svd(core-core.mean(0),full_matrices=False)
 return {'hull':A,'pca':B}

def estimate(v,A,extent,qq):
 c=np.c_[v[:,:2]@A.T,v[:,2]]
 s=np.ptp(c,axis=0) if extent=='full' else np.diff(np.quantile(c,qq,axis=0),axis=0)[0]
 return np.r_[np.sort(s[:2])[::-1],s[2]]
