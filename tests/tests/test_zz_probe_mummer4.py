# Temporary CI diagnostic for MUMmer 4 + ANImf; not for merging.
import os, shutil, subprocess, glob
import pytest

GEN = os.path.join(os.path.dirname(os.path.abspath(__file__)), '../genomes')

def _run(cmd, **kw):
    r = subprocess.run(cmd, capture_output=True, text=True, **kw)
    return "CMD {0}\nexit={1}\nSTDOUT {2}\nSTDERR {3}\n".format(' '.join(cmd), r.returncode, r.stdout[-1500:], r.stderr[-1500:])

def _sizes(d):
    return '\n'.join('{0} {1}'.format(os.path.relpath(f, d), os.path.getsize(f)) for f in sorted(glob.glob(d + '/**', recursive=True)) if os.path.isfile(f))

def test_probe_mummer4(tmp_path):
    out = []
    ref = os.path.abspath(os.path.join(GEN, 'Enterococcus_faecalis_T2.fna'))
    out.append(_run(['nucmer', '--version']))
    # 1) plain paths
    d1 = tmp_path / 'plain'; d1.mkdir()
    out.append(_run(['nucmer', '--mum', '-p', str(d1 / 'p'), '-c', '65', '-g', '90', ref, ref]))
    # 2) symlinked inputs with neutral names
    d2 = tmp_path / 'links'; d2.mkdir()
    os.symlink(ref, d2 / 'genome_0.fasta'); os.symlink(ref, d2 / 'genome_1.fasta')
    out.append(_run(['nucmer', '--mum', '-p', str(d2 / 'pair_0_1'), '-c', '65', '-g', '90', str(d2 / 'genome_0.fasta'), str(d2 / 'genome_1.fasta')]))
    out.append(_run(['delta-filter', '-r', '-q', str(d2 / 'pair_0_1.delta')]))
    out.append("plain files:\n" + _sizes(str(d1)) + "\nlinks files:\n" + _sizes(str(d2)))
    # 3) dRep ANImf on normal names through the new code
    import drep.d_cluster.external as ext
    d3 = tmp_path / 'drep'; d3.mkdir()
    g2 = str(tmp_path / 'copy_T2.fna'); shutil.copy(ref, g2)
    df = ext.run_pairwise_ANImf([ref, g2], str(d3) + '/', processors=2)
    out.append("dRep ANImf:\n" + df[['querry', 'reference', 'alignment_length', 'ani']].to_string())
    out.append("drep files:\n" + _sizes(str(d3)))
    pytest.fail('\n=====\n'.join(out))
