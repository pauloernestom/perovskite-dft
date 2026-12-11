"""Explicit, opt-in Quantum ESPRESSO workflows. No simulated energies."""
import hashlib
import json
import re
import subprocess
from pathlib import Path
import numpy as np
from ase import Atoms
from ase.io import write, read

def cubic_cspbi3(a=6.3):
    if not np.isfinite(a) or a<=0:
        raise ValueError("Invalid lattice")
    return Atoms("CsPbI3", scaled_positions=[[0,0,0],[.5,.5,.5],[.5,.5,0],[.5,0,.5],[0,.5,.5]], cell=np.eye(3)*a,pbc=True)

def verify_pseudos(atoms, manifest, directory):
    """Manifest maps element to filename, sha256, source and functional."""
    directory=Path(directory).resolve()
    mapping={}
    for element in sorted(set(atoms.get_chemical_symbols())):
        item=manifest[element]
        name=item["filename"]
        if Path(name).name!=name or not name.lower().endswith(".upf"):
            raise ValueError("Expected local UPF basename")
        if not item.get("source") or not item.get("functional"):
            raise ValueError("Missing provenance")
        p=directory/name
        if hashlib.sha256(p.read_bytes()).hexdigest()!=item["sha256"].lower():
            raise ValueError(f"Checksum mismatch: {name}")
        mapping[element]=name
    if len({manifest[e]["functional"].lower() for e in mapping})!=1:
        raise ValueError("Inconsistent pseudopotential functionals")
    return mapping

def band_path(atoms,npoints=80):
    return atoms.cell.bandpath("GXMGRX,MR",npoints=npoints).kpts

def write_pw(atoms,path,pseudos,pseudo_dir,*,calculation="scf",ecutwfc=60,ecutrho=480,kpts=(4,4,4),prefix="cspbi3",outdir="./scratch",nbnd=None,soc=False):
    if calculation not in {"scf","relax","vc-relax","nscf","bands"}:
        raise ValueError("Unsupported calculation")
    if not np.isfinite([ecutwfc,ecutrho]).all() or not 0<ecutwfc<=ecutrho:
        raise ValueError("Invalid cutoffs")
    if set(atoms.get_chemical_symbols())-set(pseudos):
        raise ValueError("Missing pseudopotentials")
    if not re.fullmatch(r"[A-Za-z0-9_-]+",prefix):
        raise ValueError("Invalid prefix")
    system=dict(ecutwfc=ecutwfc,ecutrho=ecutrho,occupations="fixed")
    if nbnd is not None:
        if not isinstance(nbnd,int) or nbnd<1: raise ValueError("Invalid nbnd")
        system["nbnd"]=nbnd
    if soc: system.update(noncolin=True,lspinorb=True)
    if calculation in {"nscf","bands"} and nbnd is None:
        raise ValueError("Specify nbnd for unoccupied states")
    data={"control":dict(calculation=calculation,prefix=prefix,outdir=str(Path(outdir).resolve()),pseudo_dir=str(Path(pseudo_dir).resolve()),tprnfor=True,tstress=True),"system":system,"electrons":{"conv_thr":1e-8}}
    if calculation in {"relax","vc-relax"}:
        data["ions"]={"ion_dynamics":"bfgs"}
        data["control"].update(forc_conv_thr=1e-4,etot_conv_thr=1e-5)
    if calculation=="vc-relax": data["cell"]={"cell_dynamics":"bfgs","press_conv_thr":.5}
    if calculation=="nscf": system["occupations"]="tetrahedra"
    if calculation=="bands":
        k=np.asarray(kpts,float)
        if k.ndim!=2 or k.shape[1]!=3: raise ValueError("Explicit fractional band path required")
        kpts=np.column_stack([k,np.ones(len(k))])
    Path(outdir).mkdir(parents=True,exist_ok=True)
    path=Path(path).resolve()
    path.parent.mkdir(parents=True,exist_ok=True)
    write(path,atoms,format="espresso-in",input_data=data,pseudopotentials=pseudos,kpts=kpts)
    return path

def run_qe(input_path, executable="pw.x", launcher=(), timeout=None):
    """Run locally, retain stdout/stderr, require normal QE termination."""
    p=Path(input_path).resolve()
    output=p.with_suffix(".out")
    if output.exists(): raise FileExistsError(output)
    with output.open("x") as f:
        subprocess.run([*launcher,executable,"-in",str(p)],cwd=p.parent,stdout=f,stderr=subprocess.STDOUT,check=True,timeout=timeout)
    if "JOB DONE." not in output.read_text(errors="replace"):
        raise RuntimeError(f"Incomplete QE job: {output}")
    return output

def read_energy(path):
    """Final SCF total energy in eV, from completed QE output."""
    text=Path(path).read_text(errors="replace")
    if "JOB DONE." not in text or "convergence NOT achieved" in text:
        raise ValueError("Incomplete or unconverged calculation")
    matches=re.findall(r"!\s+total energy\s+=\s+([-+\d.EeDd]+)\s+Ry",text)
    if not matches: raise ValueError("No converged SCF energy")
    from ase.units import Rydberg
    return float(matches[-1].replace("D","E").replace("d","e"))*Rydberg

def convergence(parameters,energies_ev,natoms,tolerance_mev=1):
    """Compare to final reference; require all subsequent points within tolerance."""
    e=np.asarray(energies_ev,float)
    if e.ndim!=1 or len(e)<2 or len(parameters)!=len(e) or not np.isfinite(e).all() or natoms<=0 or tolerance_mev<=0:
        raise ValueError("Invalid convergence series")
    delta=1000*abs(e-e[-1])/natoms
    idx=next((i for i in range(len(e)-1) if np.all(delta[i:]<=tolerance_mev)),None)
    return {"delta_mev_atom":delta,"recommended":None if idx is None else parameters[idx]}

def write_post(path,kind,prefix="cspbi3",outdir="./scratch"):
    if kind not in {"bands","dos"}: raise ValueError("Unknown postprocessor")
    if not re.fullmatch(r"[A-Za-z0-9_-]+",prefix): raise ValueError("Invalid prefix")
    path=Path(path).resolve()
    path.parent.mkdir(parents=True,exist_ok=True)
    key="filband" if kind=="bands" else "fildos"
    extra="lsym=.false.," if kind=="bands" else "DeltaE=0.02,"
    path.write_text(f"&{kind.upper()}\n prefix='{prefix}',\n outdir='{Path(outdir).resolve()}',\n {key}='{prefix}.{kind}.dat',\n {extra}\n/\n")
    return path

def read_dos(path):
    """QE dos.x non-spin-polarized table: E, DOS, integrated DOS."""
    a=np.loadtxt(path,ndmin=2)
    if a.shape[1]!=3 or not np.isfinite(a).all() or np.any(np.diff(a[:,0])<=0):
        raise ValueError("Expected ordered three-column DOS")
    return a

def read_bands(path):
    """Read bands.x filband (not .gnu); return QE k-point coordinates and energies in eV."""
    s=Path(path).read_text()
    m=re.search(r"nbnd\s*=\s*(\d+)\s*,?\s*nks\s*=\s*(\d+)\s*/",s,re.I)
    if not m: raise ValueError("Missing bands header")
    nb,nk=map(int,m.groups())
    vals=np.array([float(v.replace("D","E")) for v in s[m.end():].split()])
    if len(vals)!=nk*(nb+3): raise ValueError("Unexpected bands dimensions")
    a=vals.reshape(nk,nb+3)
    return a[:,:3],a[:,3:]
