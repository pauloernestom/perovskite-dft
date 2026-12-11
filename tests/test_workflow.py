import hashlib
import numpy as np
import pytest
from perovskite_dft import *
from ase.units import Rydberg

def test_structure():
    a=cubic_cspbi3()
    assert len(a)==5
    assert a.get_volume()==pytest.approx(6.3**3)

def test_manifest(tmp_path):
    a=cubic_cspbi3()
    m={}
    for e in ("Cs","Pb","I"):
        p=tmp_path/(e+".UPF")
        p.write_text("TEST ONLY")
        m[e]=dict(filename=p.name,sha256=hashlib.sha256(p.read_bytes()).hexdigest(),source="synthetic fixture",functional="PBE")
    assert len(verify_pseudos(a,m,tmp_path))==3
    (tmp_path/"Cs.UPF").write_text("changed")
    with pytest.raises(ValueError): verify_pseudos(a,m,tmp_path)

@pytest.mark.parametrize("kind",["scf","relax","vc-relax","nscf","bands"])
def test_input(tmp_path,kind):
    a=cubic_cspbi3()
    p=write_pw(a,tmp_path/"pw.in",{e:e+".UPF" for e in ("Cs","Pb","I")},tmp_path,calculation=kind,nbnd=40,kpts=band_path(a) if kind=="bands" else (4,4,4))
    s=p.read_text()
    assert kind in s and "ATOMIC_POSITIONS" in s and "K_POINTS" in s

def test_synthetic_energy(tmp_path):
    p=tmp_path/"fake.out"
    p.write_text("!    total energy = -100.0 Ry\nJOB DONE.\n")
    assert read_energy(p)==pytest.approx(-100*Rydberg)
    p.write_text("! total energy = -100 Ry")
    with pytest.raises(ValueError): read_energy(p)

def test_synthetic_convergence():
    r=convergence([30,50,70],[-100,-100.001,-100.002],5)
    assert r["recommended"]==30
    assert convergence([30,50],[-100,-101],5)["recommended"] is None

def test_post(tmp_path):
    p=write_post(tmp_path/"dos.in","dos")
    assert "&DOS" in p.read_text()
    d=tmp_path/"synthetic.dat"
    np.savetxt(d,[[0,1,0],[1,2,1]])
    assert read_dos(d).shape==(2,3)

def test_synthetic_bands(tmp_path):
    p=tmp_path/"bands.dat"
    p.write_text("&plot nbnd=2, nks=2 /\n0 0 0\n-1 2\n0.5 0 0\n-2 3\n")
    k,e=read_bands(p)
    assert k.shape==(2,3)
    np.testing.assert_allclose(e,[[-1,2],[-2,3]])
