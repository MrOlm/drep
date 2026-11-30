# Temporary CI diagnostic for MUMmer 4 + ANImf; not for merging.
import os, shutil, subprocess, glob
import pytest

GEN = os.path.join(os.path.dirname(os.path.abspath(__file__)), '../genomes')

def _run(cmd, **kw):
    r = subprocess.run(cmd, capture_output=True, text=True, **kw)
    return "CMD {0}\nexit={1}\nSTDOUT {2}\nSTDERR {3}\n".format(' '.join(cmd), r.returncode, r.stdout[-800:], r.stderr[-1500:])

def _sizes(d):
    return '\n'.join('{0} {1}'.format(os.path.relpath(f, d), os.path.getsize(f)) for f in sorted(glob.glob(d + '/**', recursive=True)) if os.path.isfile(f) or os.path.islink(f))

def test_probe_mummer4(tmp_path, monkeypatch):
    out = []
    sakai = os.path.abspath(os.path.join(GEN, 'Escherichia_coli_Sakai.fna'))
    d1 = tmp_path / 'plain'; d1.mkdir()
    out.append(_run(['nucmer', '--mum', '-p', str(d1 / 'p'), '-c', '65', '-g', '90', sakai, sakai]))
    out.append("plain files:\n" + _sizes(str(d1)))
    import drep.d_cluster.external as ext
    monkeypatch.chdir(tmp_path)
    for label, name in [('normal', 'copy_Sakai.fna'), ('evil', 'bin2_$(touch drep_poc.txt).fna')]:
        d3 = tmp_path / ('drep_' + label); d3.mkdir()
        g2 = str(tmp_path / name); shutil.copy(sakai, g2)
        df = ext.run_pairwise_ANImf([sakai, g2], str(d3) + '/', processors=2)
        out.append("dRep ANImf {0}:\n".format(label) + df[['querry', 'reference', 'alignment_length', 'ani']].to_string())
        out.append("files {0}:\n".format(label) + _sizes(str(d3)))
        os.remove(g2)
    out.append("poc exists: {0}".format(os.path.exists(tmp_path / 'drep_poc.txt')))
    pytest.fail('\n=====\n'.join(out))
