"""Render identical public structure with invented display markers only.

This is not a molecular analysis or a modeled variant. PDB 1CFD is the
public calcium-free calmodulin structure from Xenopus laevis (Kuboniwa et
al., Nature Structural Biology 1995, DOI 10.1038/nsb0995-768).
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
PDB = HERE / "1cfd.pdb"
OUT = HERE / "public_structure_8panels.png"
# Public template residue identifiers: arbitrary, display only, no biological meaning.
MARKERS = ((True, (126, 77, 54)), (False, (148, 58)),
           (True, (140, 74, 115)), (False, (99, 4, 53)))
PALETTE = np.array([[0.60,0.61,0.63], [0.80,0.81,0.82], [0.02,0.60,0.33],
                    [0.78,0.14,0.56]])
RADII = {"C":1.70,"N":1.55,"O":1.52,"S":1.80,"P":1.80}

def parse_pdb(path):
    atoms, residues, ca, secondary = [], [], {}, {}
    for line in path.read_text().splitlines():
        if line.startswith("ENDMDL"):
            break
        if line.startswith("HELIX"):
            for r in range(int(line[21:25]), int(line[33:37])+1):
                secondary[r] = "H"
        elif line.startswith("SHEET"):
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

def orient(atoms, ca):
    centre = ca.mean(axis=0)
    _, _, axes = np.linalg.svd(ca-centre, full_matrices=False)
    rot = axes.T.copy()
    if np.linalg.det(rot) < 0:
        rot[:,2] *= -1
    # Viewing angle only, not a physical transformation or alignment.
    theta = np.deg2rad(15)
    turn = np.array([[1,0,0],[0,np.cos(theta),-np.sin(theta)],
                           [0,np.sin(theta),np.cos(theta)]])
    rotation = rot @ turn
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

def main():
    atoms,radii,atomres,ca,res,secondary=parse_pdb(PDB)
    atoms,ca=orient(atoms,ca)
    ribbon=ribbon_mesh(ca,res,secondary)
    surf,norm=surface_mesh(atoms,radii)
    closest=cKDTree(atoms).query(surf.mean(axis=1))[1]
    face_res=atomres[closest]
    ribbon_res=res[cKDTree(ca).query(ribbon.mean(axis=1))[1]]
    ribbon_base=PALETTE[(ribbon_res>74).astype(int)]
    surface_base=PALETTE[(face_res>74).astype(int)]
    # Residue 1 is the resolved N-terminal Ala; its first heavy atom is N.
    nt_atom=atoms[atomres==1][0]
    # A single projection and public structure are shared by all panels.
    xlim=(atoms[:,0].min()-3,atoms[:,0].max()+3)
    ylim=(atoms[:,1].min()-3,atoms[:,1].max()+3)
    fig, axes=plt.subplots(2,4,figsize=(13,6.2))
    fig.subplots_adjust(left=.065,right=.99,top=.84,bottom=.19,wspace=.035,hspace=.09)
    for j,(show_nt,variant_sites) in enumerate(MARKERS):
        ax=axes[0,j]
        parts=[ribbon]; colours=[ribbon_base]
        annotations=[(r,3) for r in variant_sites]
        if show_nt: annotations.append((1,2))
        for r,k in annotations:
            fragment=atoms[atomres==r]
            if len(fragment)==0:
                continue
            # Mark an existing public atom furthest toward the viewing direction.
            centre=nt_atom if r==1 else fragment[fragment[:,2].argmax()]
            sphere=sphere_mesh(centre)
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
            ax.annotate("Ala1", xy=nt_atom[:2], xytext=(8,-13), textcoords="offset points",
                        fontsize=8,color="#078A50",fontweight="bold",
                        arrowprops={"arrowstyle":"-","color":"#078A50","lw":0.9})
        axes[1,j].text(.5,-.09,f"Example {j+1}",transform=axes[1,j].transAxes,
                       ha="center",va="top",fontsize=13,fontweight="bold",color="#36434A")
    fig.text(.025,.685,"Cartoon-like trace",rotation=90,ha="center",va="center",fontsize=11,color="#53616A")
    fig.text(.025,.355,"Surface preview",rotation=90,ha="center",va="center",fontsize=11,color="#53616A")
    fig.suptitle("Public structure visualization | PDB 1CFD",fontsize=20,fontweight="bold",y=.965)
    fig.text(.5,.875,"Identical public template in every panel • hypothetical Nt-Ac and variant-site callouts",
             ha="center",fontsize=11,color="#53616A")
    fig.legend(handles=[Patch(facecolor=PALETTE[i],label=label) for i,label in enumerate(
        ["N-terminal half","C-terminal half","Hypothetical Nt-Ac (Ala1)","Hypothetical variant site"])],
        ncol=4,loc="lower center",bbox_to_anchor=(.5,.095),frameon=True,
        fontsize=10,columnspacing=2)
    fig.text(.5,.048,"Display annotations only. No acetylation or substitutions modeled; no research results or modification assignments.",
             fontsize=9,ha="center",color="#53616A")
    fig.savefig(OUT,dpi=200,facecolor="white")
    plt.close(fig)
    print(f"Saved {OUT.name}: {len(atoms)} public atoms; 8 display panels")

if __name__=="__main__":
    main()
