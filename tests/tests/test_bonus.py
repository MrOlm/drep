import os
import glob
import gzip
import shutil
import pandas as pd
import importlib
import logging
import subprocess
import pytest

import tests.test_utils as test_utils

class Empty():
    pass

@pytest.fixture()
def self():
    # Set up
    self = Empty()
    self.genomes = test_utils.load_test_genomes()
    self.wd_loc = test_utils.load_test_wd_loc()
    self.s_wd_loc = test_utils.load_solutions_wd()
    self.zipped_genome = test_utils.load_zipped_genome()

    importlib.reload(logging)
    if os.path.isdir(self.wd_loc):
        shutil.rmtree(self.wd_loc)
    os.mkdir(self.wd_loc)

    yield self

    importlib.reload(logging)
    if os.path.isdir(self.wd_loc):
        shutil.rmtree(self.wd_loc)
    os.mkdir(self.wd_loc)


# class test_bonus():
#     def __init__(self):
#         pass
#
#     def setUp(self):
#         self.genomes = test_utils.load_test_genomes()
#         self.wd_loc = test_utils.load_test_wd_loc()
#         self.s_wd_loc = test_utils.load_solutions_wd()
#         self.zipped_genome = test_utils.load_zipped_genome()
#
#         importlib.reload(logging)
#         if os.path.isdir(self.wd_loc):
#             shutil.rmtree(self.wd_loc)
#         os.mkdir(self.wd_loc)
#
#     def run(self):
#         self.setUp()
#         self.test_drep_scaffold_level()
#         self.tearDown()
#
#         self.setUp()
#         self.test_drep_scaffold_level2()
#         self.tearDown()
#
#         self.setUp()
#         self.test_drep_scaffold_level3()
#         self.tearDown()
#
#         self.setUp()
#         self.test_drep_scaffold_level4()
#         self.tearDown()
#
#         self.setUp()
#         self.test_drep_scaffold_level5()
#         self.tearDown()
#
#         self.setUp()
#         self.test_parse_stb()
#         self.tearDown()
#
#         self.setUp()
#         self.test_parse_stb2()
#         self.tearDown()

@pytest.mark.requires_mummer
def test_drep_scaffold_level(self):
    '''
    test ScaffoldLevel_dRep.py basicaly
    '''
    script_loc = os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../helper_scripts/ScaffoldLevel_dRep.py')

    cmd = "{0} -f {1} {1} -o {2}".format(script_loc, self.genomes[0], self.wd_loc)
    print(cmd)
    subprocess.call(cmd, shell=True)

    outs = glob.glob(self.wd_loc + '/*')
    assert(len(outs) == 3)
    f = [o for o in outs if 'DereplicationInfo.csv' in o][0]
    Rdb = pd.read_csv(f)
    assert len(Rdb) == 5

@pytest.mark.requires_mummer
def test_drep_scaffold_level_2(self):
    '''
    test ScaffoldLevel_dRep.py with --IgnoreSameScaffolds
    '''
    script_loc = os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../helper_scripts/ScaffoldLevel_dRep.py')

    cmd = "{0} -f {1} {1} -o {2} --IgnoreSameScaffolds".format(script_loc, self.genomes[0], self.wd_loc)
    print(cmd)
    subprocess.call(cmd, shell=True)

    outs = glob.glob(self.wd_loc + '/*')
    assert(len(outs) == 3)
    f = [o for o in outs if 'DereplicationInfo.csv' in o][0]
    Rdb = pd.read_csv(f)
    assert len(Rdb) == 0

@pytest.mark.requires_mummer
def test_drep_scaffold_level_3(self):
    '''
    test ScaffoldLevel_dRep.py with a single fasta file
    '''
    script_loc = os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../helper_scripts/ScaffoldLevel_dRep.py')

    cmd = "{0} -f {1} -o {2}".format(script_loc, self.genomes[0], self.wd_loc)
    print(cmd)
    subprocess.call(cmd, shell=True)

    outs = glob.glob(self.wd_loc + '/*')
    assert(len(outs) == 4)
    f = [o for o in outs if 'DereplicationInfo.csv' in o][0]
    Rdb = pd.read_csv(f)
    assert len(Rdb) == 0

@pytest.mark.requires_mummer
def test_drep_scaffold_level_4(self):
    '''
    test for graceful crash
    '''
    script_loc = os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../helper_scripts/ScaffoldLevel_dRep.py')

    cmd = "{0} -f {1} -o {2}".format(script_loc, self.zipped_genome, self.wd_loc)
    print(cmd)
    try:
        subprocess.call(cmd, shell=True, timeout=10)
    except subprocess.TimeoutExpired:
        print("Command timed out after 10 seconds")

    outs = glob.glob(self.wd_loc + '/*')
    assert(len(outs) == 1), outs

@pytest.mark.requires_mummer
def test_drep_scaffold_level_5(self):
    '''
    test breaking things into chunks
    '''
    script_loc = os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../helper_scripts/ScaffoldLevel_dRep.py')

    cmd = "{0} -f {1} -o {2} -m 1000000".format(script_loc, [g for g in self.genomes if 'Enterococcus_faecalis_YI6' in g][0], self.wd_loc)
    print(cmd)
    subprocess.call(cmd, shell=True)

    outs = glob.glob(self.wd_loc + '/*')
    assert(len(outs) == 4), outs

def test_parse_stb(self):
    '''
    test parse_stb.py basicaly
    '''
    script_loc = os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../helper_scripts/parse_stb.py')
    out_loc = self.wd_loc + '/test.stb'

    cmd = "{0} --reverse -f {1} -o {2}".format(script_loc, ' '.join(self.genomes), out_loc)
    print(cmd)
    print('testeeeeeee')
    subprocess.call(cmd, shell=True)

    db = pd.read_csv(out_loc, sep='\t', names=['scaffold', 'bin'])
    assert len(db) == 124
    assert len(db['bin'].unique()) == 5

    # Do it the regular way
    new_out = out_loc + '_genomes_'
    cmd = "{0} -f {1} -s {2} -o {3}".format(script_loc, self.genomes[0], out_loc, new_out)
    print(cmd)
    subprocess.call(cmd, shell=True)

    out_genomes = glob.glob(new_out + '*')
    print(out_genomes)
    assert len(out_genomes) == 1

def test_parse_stb_2(self):
    '''
    test parse_stb.py on zipped genomes
    '''
    script_loc = os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../helper_scripts/parse_stb.py')
    out_loc = self.wd_loc + '/test.stb'

    cmd = "{0} --reverse -f {1} -o {2}".format(script_loc, self.zipped_genome, out_loc)
    print(cmd)
    subprocess.call(cmd, shell=True)

    db = pd.read_csv(out_loc, sep='\t', names=['scaffold', 'bin'])
    assert len(db) == 1
    print(db)

    # Do it the regular way
    new_out = out_loc + '_genomes_'
    cmd = "{0} -f {1} -s {2} -o {3}".format(script_loc, self.zipped_genome, out_loc, new_out)
    print(cmd)
    subprocess.call(cmd, shell=True)

    out_genomes = glob.glob(new_out + '*')
    assert len(out_genomes) == 1, out_genomes

def test_parse_stb_3(self):
    '''
    test parse_stb.py on list of genomes
    '''
    script_loc = os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../helper_scripts/parse_stb.py')
    out_loc = self.wd_loc + '/test.stb'
    list_loc = self.wd_loc + '/test_genomes.txt'

    # Write the list
    with open(list_loc, 'w') as o:
        for genome in self.genomes:
            o.write(genome + '\n')

    cmd = f"{script_loc} --reverse -f {list_loc} -o {out_loc}"
    print(cmd)
    subprocess.call(cmd, shell=True)

    db = pd.read_csv(out_loc, sep='\t', names=['scaffold', 'bin'])
    assert len(db) == 124
    assert len(db['bin'].unique()) == 5


def _load_scaffold_level_module():
    """ScaffoldLevel_dRep.py is a script, not a package module; load it by path."""
    import importlib.util
    loc = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                       '../../helper_scripts/ScaffoldLevel_dRep.py')
    spec = importlib.util.spec_from_file_location('scaffold_level_drep', loc)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


@pytest.mark.parametrize('suffix, opener', [('.fa', open), ('.fa.gz', gzip.open)])
def test_load_scaffold2length(tmp_path, suffix, opener):
    """Count the first sequence line of every record, regardless of wrapping."""
    m = _load_scaffold_level_module()
    path = tmp_path / ('records' + suffix)
    with opener(path, 'wt') as handle:
        handle.write('>single description\nXXXXXXXX\n>wrapped\nXXXX\nXXXX\n>last\nXX')

    lengths = m.load_scaffold2length(str(path))
    assert lengths.to_dict('list') == {
        'scaffold': ['single', 'wrapped', 'last'],
        'length': [8, 8, 2],
    }


@pytest.mark.requires_mummer
def test_scaffold_level_nucmer_threads_flag():
    """
    Regression test: nucmer only grew -t/--threads in MUMmer 4. MUMmer 3 (which
    is what `conda install mummer` still installs, as 3.23) errors out with
    "Unknown option: t" rather than ignoring it, so passing -t unconditionally
    made this script fail outright on MUMmer 3.
    """
    m = _load_scaffold_level_module()
    exe = shutil.which('nucmer')
    assert exe is not None, "nucmer not installed"

    supported = m.nucmer_supports_threads(exe)

    cmd = m.gen_mummer_cmd(exe=exe, method='mum', prefix='p', c='65', maxgap='90',
                           p=6, noextend='False', reference='r.fa', querry='q.fa')

    # -t is passed if and only if this nucmer understands it
    assert ('-t' in cmd) == supported, \
        f"nucmer supports -t = {supported}, but command was: {' '.join(cmd)}"

    # The command must always be well formed regardless
    assert cmd[0] == exe
    assert cmd[-2:] == ['r.fa', 'q.fa']


def test_scaffold_level_nucmer_threads_detection_is_safe():
    """An exe that doesn't exist must report 'no -t support', not raise."""
    m = _load_scaffold_level_module()
    assert m.nucmer_supports_threads('/nonexistent/nucmer-does-not-exist') is False
