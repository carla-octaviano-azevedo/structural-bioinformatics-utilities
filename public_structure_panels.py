"""Render identical public structure with invented display markers only.

This illustration uses human wild-type GAPDH, PDB 8G17, chain A.
Choi et al., PNAS 2023, DOI 10.1073/pnas.2302471120. Cys152 and His179
are public catalytic annotations in UniProt P04406. The Nt-Ac and
variant-site callouts are hypothetical; no molecular change is modeled.
The surface is a visual van der Waals envelope approximation.
"""
import os
from pathlib import Path
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.spatial import cKDTree
from skimage.measure import marching_cubes
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection
from matplotlib.patches import Patch

HERE = Path(__file__).resolve().parent
PDB = HERE / "8g17.pdb"
OUT = HERE / "public_structure_8panels.png"
# Public template residue identifiers: arbitrary, display only, no biological meaning.
MARKERS = ((True, (27, 101, 262)), (False, (57, 216)),
           (True, (68, 240, 305)), (False, (37, 124, 285)))
CATALYTIC = (152, 179)
NTERM = 2  # first resolved residue (Gly2), not an observed Nt-Ac assignment
PALETTE = np.array([[0.60,0.61,0.63], [0.80,0.81,0.82], [0.02,0.60,0.33],
                    [0.78,0.14,0.56], [0.98,0.72,0.02]])
RADII = {"C":1.70,"N":1.55,"O":1.52,"S":1.80,"P":1.80}

def parse_pdb(path):
    atoms, residues, ca, secondary = [], [], {}, {}
    for line in path.read_text().splitlines():
        if line.startswith("ENDMDL"):
            break
        if line.startswith("HELIX") and line[19] == "A":
            for r in range(int(line[21:25]), int(line[33:37])+1):
                secondary[r] = "H"
        elif line.startswith("SHEET") and line[21] == "A":
            for r in range(int(line[22:26]), int(line[33:37])+1):
                secondary[r] = "S"
        elif line.startswith("ATOM  "):
            if line[16] not in " A" or line[21] != "A":
                continue
            element = line[76:78].strip().upper()
            if element not in RADII:
                continue
            residue = int(line[22:26])
            xyz = [float(line[30:38]), float(line[38:46]), float(line[46:54])]
            atoms.append((xyz, RADII[element]))
            residues.append(residue)
            if line[12:16].strip() == "CA":
                ca[residue] = xyz
    assert atoms and len(ca) > 50
    res = np.array(sorted(ca))
    return (np.array([a[0] for a in atoms]), np.array([a[1] for a in atoms]),
            np.array(residues), np.array([ca[r] for r in res]), res, secondary)

def orient(atoms, ca, atomres):
    centre = ca.mean(axis=0)
    # Select a viewing direction facing the publicly annotated catalytic region.
    z = normalise(atoms[np.isin(atomres, CATALYTIC)].mean(axis=0)-centre)
    _, _, axes = np.linalg.svd(ca-centre, full_matrices=False)
    x = normalise(axes[0] - np.dot(axes[0], z)*z)
    y = normalise(np.cross(z, x))
    rotation = np.column_stack([x, y, z])
    return (atoms-centre) @ rotation, (ca-centre) @ rotation

def normalise(v):
    return v/np.maximum(np.linalg.norm(v,axis=-1,keepdims=True),1e-9)

def tube_mesh(points, widths, depths):
    tangent = normalise(np.gradient(points,axis=0))
    # Curvature-derived local frames, with a stable fallback for straight segments.
    normal = np.gradient(tangent,axis=0)
    normal -= np.sum(normal*tangent,axis=1)[:,None]*tangent
    for i in range(len(normal)):
        if np.linalg.norm(normal[i]) < 1e-5:
            axis = np.eye(3)[np.argmin(abs(tangent[i]))]
            normal[i] = np.cross(tangent[i],axis)
        if i and np.dot(normal[i],normal[i-1]) < 0:
            normal[i] *= -1
    normal = normalise(normal)
    binormal = normalise(np.cross(tangent,normal))
    angle = np.linspace(0,2*np.pi,12,endpoint=False)
    ring = points[:,None,:]+normal[:,None,:]*widths[:,None,None]*np.cos(angle)[None,:,None]+binormal[:,None,:]*depths[:,None,None]*np.sin(angle)[None,:,None]
    face = []
    for i in range(len(points)-1):
        for j in range(len(angle)):
            k = (j+1)%len(angle)
            face.extend([(ring[i,j],ring[i,k],ring[i+1,j]),
                         (ring[i,k],ring[i+1,k],ring[i+1,j])])
    return np.array(face)

def ribbon_mesh(ca, res, secondary):
    ss = np.arange(len(ca))
    t = np.linspace(0, len(ca)-1, (len(ca)-1)*7+1)
    points = CubicSpline(ss, ca, axis=0)(t)
    nearest = np.minimum(np.rint(t).astype(int),len(res)-1)
    # Ribbon thickness is for visualization, not a molecular dimension.
    w = np.array([1.05 if secondary.get(int(res[i]))=="H" else
                  0.94 if secondary.get(int(res[i]))=="S" else 0.21 for i in nearest])
    d = np.array([0.16 if secondary.get(int(res[i])) in ("H","S") else 0.21
                  for i in nearest])
    triangles = tube_mesh(points,w,d)
    return triangles

def surface_mesh(atoms,radii):
    step = .45
    lower = atoms.min(axis=0)-4
    upper = atoms.max(axis=0)+4
    dims = np.ceil((upper-lower)/step).astype(int)+1
    field = np.full(tuple(dims), 5, dtype=np.float32)
    for xyz, rad in zip(atoms,radii):
        # Small smoothing buffer; this is an approximate display envelope.
        rad = rad+0.35
        mid = (xyz-lower)/step
        l = np.maximum(0,np.floor(mid-(rad+1)/step).astype(int))
        h = np.minimum(dims,np.ceil(mid+(rad+1)/step).astype(int)+1)
        grid = np.ogrid[l[0]:h[0],l[1]:h[1],l[2]:h[2]]
        dist = np.sqrt(sum((grid[k]*step+lower[k]-xyz[k])**2 for k in range(3)))-rad
        block = tuple(slice(a,b) for a,b in zip(l,h))
        field[block] = np.minimum(field[block],dist)
    v,f,n,_ = marching_cubes(field,0,spacing=(step,step,step))
    v+=lower
    return v[f], n[f].mean(axis=1)

def sphere_mesh(centre,radius=1.1):
    p = np.linspace(0,np.pi,10)
    t = np.linspace(0,2*np.pi,18,endpoint=False)
    grid = np.stack(np.broadcast_arrays(np.sin(p[:,None])*np.cos(t),
                                       np.sin(p[:,None])*np.sin(t),
                                       np.cos(p[:,None])+np.zeros_like(t)),axis=-1)*radius+centre
    faces=[]
    for i in range(len(p)-1):
        for j in range(len(t)):
            k=(j+1)%len(t)
            faces.extend([(grid[i,j],grid[i,k],grid[i+1,j]),
                          (grid[i,k],grid[i+1,k],grid[i+1,j])])
    return np.array(faces)

def render(ax,triangles,base,normal=None):
    if normal is None:
        normal = np.cross(triangles[:,1]-triangles[:,0],
                          triangles[:,2]-triangles[:,0])
    normal=normalise(normal)
    light=normalise(np.array([-0.5,0.7,1.0]))
    # Consistent lighting for visible polygons, with ambient fill.
    facing=np.where(normal[:,2:3]<0,-normal,normal)
    lighting=0.47+0.53*np.clip(facing@light,0,1)
    colours=np.clip(base*lighting[:,None]+0.12*np.maximum(facing[:,2:3],0)**6,0,1)
    order=np.argsort(triangles[:,:,2].mean(axis=1))
    ax.add_collection(PolyCollection(triangles[order,:,:2],facecolors=colours[order],
                                    linewidths=0,antialiased=False))
    ax.set_aspect("equal")
    ax.axis("off")

def select_visible_view(surf, face_res):
    """Choose a camera showing real annotated surface patches, if exposed."""
    centres = surf.mean(axis=1)
    # Use a coarse projection of the public surface mesh (display geometry only).
    candidates = [np.array([0.0,0.0,1.0])]
    for i in range(60):
        z = 1 - 2*(i+.5)/60
        phi = i*np.pi*(3-np.sqrt(5))
        r = np.sqrt(1-z*z)
        candidates.append(np.array([r*np.cos(phi),r*np.sin(phi),z]))
    wanted = np.isin(face_res,[NTERM,*CATALYTIC])
    marker_sites = {r for _, sites in MARKERS for r in sites}
    variant_mask = np.isin(face_res, list(marker_sites))
    best, best_score = np.eye(3), -1
    for z in candidates:
        ref = np.array([1.,0.,0.]) if abs(z[0])<.9 else np.array([0.,1.,0.])
        x = normalise(ref - ref.dot(z)*z)
        y = normalise(np.cross(z,x))
        rot = np.column_stack([x,y,z])
        q = centres @ rot
        ij = np.floor((q[:,:2]-q[:,:2].min(axis=0))/.7).astype(int)
        nx, ny = ij.max(axis=0)+1
        index = ij[:,0]*ny + ij[:,1]
        depth = np.full(nx*ny,-1e9)
        np.maximum.at(depth,index,q[:,2])
        visible = q[:,2] >= depth[index]-.45
        hits = [np.count_nonzero(visible & (face_res==r)) for r in CATALYTIC]
        nt_hits=np.count_nonzero(visible & (face_res==NTERM))
        variants=np.count_nonzero(visible & variant_mask)
        score=8*sum(min(h,35) for h in hits)+3*min(nt_hits,35)+min(variants,100)
        if score>best_score:
            best,best_score=rot,score
    print("Selected public-surface camera by visible annotation patches.")
    return best

def main():
    atoms,radii,atomres,ca,res,secondary=parse_pdb(PDB)
    atoms,ca=orient(atoms,ca,atomres)
    surf,norm=surface_mesh(atoms,radii)
    closest=cKDTree(atoms).query(surf.mean(axis=1))[1]
    face_res=atomres[closest]
    camera=select_visible_view(surf,face_res)
    atoms, ca, surf, norm = atoms@camera, ca@camera, surf@camera, norm@camera
    ribbon=ribbon_mesh(ca,res,secondary)
    ribbon_res=res[cKDTree(ca).query(ribbon.mean(axis=1))[1]]
    ribbon_base=PALETTE[((ribbon_res>=151)&(ribbon_res<=316)).astype(int)]
    surface_base=PALETTE[((face_res>=151)&(face_res<=316)).astype(int)]
    # The first resolved N-terminal residue is Gly2.
    nt_atom=atoms[atomres==NTERM][0]
    catalytic_centre={r:atoms[atomres==r][atoms[atomres==r][:,2].argmax()] for r in CATALYTIC}
    # A single projection and public structure are shared by all panels.
    xlim=(atoms[:,0].min()-3,atoms[:,0].max()+3)
    ylim=(atoms[:,1].min()-3,atoms[:,1].max()+3)
    fig, axes=plt.subplots(2,4,figsize=(13,6.2))
    fig.subplots_adjust(left=.065,right=.99,top=.84,bottom=.22,wspace=.035,hspace=.09)
    for j,(show_nt,variant_sites) in enumerate(MARKERS):
        ax=axes[0,j]
        parts=[ribbon]; colours=[ribbon_base]
        annotations=[(r,3) for r in variant_sites]+[(r,4) for r in CATALYTIC]
        if show_nt: annotations.append((NTERM,2))
        for r,k in annotations:
            fragment=atoms[atomres==r]
            if len(fragment)==0:
                continue
            # Mark an existing public atom furthest toward the viewing direction.
            centre=nt_atom if r==NTERM else fragment[fragment[:,2].argmax()]
            sphere=sphere_mesh(centre, radius=1.35 if k==4 else 1.1)
            parts.append(sphere); colours.append(np.tile(PALETTE[k],(len(sphere),1)))
        render(ax,np.concatenate(parts),np.concatenate(colours))
        surf_colours=surface_base.copy()
        for r,k in annotations:
            surf_colours[face_res==r]=PALETTE[k]
        render(axes[1,j],surf,surf_colours,norm)
        for i in range(2):
            axes[i,j].set_xlim(xlim)
            axes[i,j].set_ylim(ylim)
            axes[i,j].text(.005,.98,chr(ord("A")+i*4+j),transform=axes[i,j].transAxes,
                           ha="left",va="top",fontsize=14,fontweight="bold")
        if show_nt:
            ax.annotate("Gly2", xy=nt_atom[:2], xytext=(-24,-19), textcoords="offset points",
                        fontsize=8,color="#078A50",fontweight="bold",
                        arrowprops={"arrowstyle":"-","color":"#078A50","lw":0.9})
        if j == 0:
            for r, offset, name in [(152, (20,-10), "Cys152"), (179, (20,13), "His179")]:
                ax.annotate(name, xy=catalytic_centre[r][:2], xytext=offset,
                            textcoords="offset points", fontsize=8, color="#856000",
                            fontweight="bold", arrowprops={"arrowstyle":"-","color":"#856000","lw":0.9})
        axes[1,j].text(.5,-.09,f"Example {j+1}",transform=axes[1,j].transAxes,
                       ha="center",va="top",fontsize=13,fontweight="bold",color="#36434A")
    fig.text(.025,.685,"Cartoon-like trace",rotation=90,ha="center",va="center",fontsize=11,color="#53616A")
    fig.text(.025,.355,"Surface preview",rotation=90,ha="center",va="center",fontsize=11,color="#53616A")
    fig.suptitle("Human GAPDH | public PDB 8G17",fontsize=20,fontweight="bold",y=.965)
    fig.text(.5,.875,"Identical public chain A in every panel • documented catalytic residues; hypothetical other callouts",
             ha="center",fontsize=11,color="#53616A")
    fig.legend(handles=[Patch(facecolor=PALETTE[i],label=label) for i,label in enumerate(
        ["NAD-binding domain","Catalytic domain","Hypothetical Nt-Ac (Gly2)","Hypothetical variant site","Catalytic residues (Cys152, His179)"])],
        ncol=3,loc="lower center",bbox_to_anchor=(.5,.075),frameon=True,
        fontsize=10,columnspacing=2)
    fig.text(.5,.035,"Catalytic residues: UniProt P04406. No acetylation or substitutions modeled; no private research data.",
             fontsize=9,ha="center",color="#53616A")
    fig.savefig(OUT,dpi=200,facecolor="white")
    plt.close(fig)
    print(f"Saved {OUT.name}: {len(atoms)} public atoms; 8 display panels")

if __name__=="__main__":
    main()
