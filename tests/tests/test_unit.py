import os
import tempfile
import pandas as pd
from collections import defaultdict

import drep
import drep.d_cluster.external

import tests.test_utils as test_utils

import pytest
class Empty():
    pass

@pytest.fixture()
def self():
    # Set up
    self = Empty()

    yield self

    # self.genomes = test_utils.load_test_genomes()
    # self.wd_loc = test_utils.load_test_wd_loc()
    # self.s_wd_loc = test_utils.load_solutions_wd()
    # self.testdir = test_utils.load_random_test_dir()
    #
    # importlib.reload(logging)
    # if os.path.isdir(self.wd_loc):
    #     shutil.rmtree(self.wd_loc)
    #
    # yield self
    #
    # # Teardown
    # logging.shutdown()
    # if os.path.isdir(self.wd_loc):
    #     shutil.rmtree(self.wd_loc)

def test_compare_dfs(self):
    '''
    test compare_dfs
    '''
    df1 = pd.DataFrame({'genome':['a', 'b', 'c'], 'value':[0, 0, 1]})
    df2 = pd.DataFrame({'genome':['c', 'b', 'a'], 'value':[1, 0, 0]})
    df3 = pd.DataFrame({'genome':['a', 'b', 'c'], 'value':[0, 0, 0]})
    df4 = pd.DataFrame({'value':[0, 0, 1], 'genome':['a', 'b', 'c']})

    assert not df1.equals(df2)
    assert not df1.equals(df3)
    assert df1.sort_index(axis=1).equals(df4.sort_index(axis=1))

    assert test_utils.compare_dfs(df1, df2, verbose=True)
    assert test_utils.compare_dfs(df1, df4, verbose=True)

    assert not test_utils.compare_dfs(df1, df3, verbose=True)

def test_scoring(self):
    '''
    test scoring calculation
    '''
    table = defaultdict(list)
    table['testnumber'].append("1")
    table['completeness'].append(100)
    table['contamination'].append(0)
    table['N50'].append(100)
    table['length'].append(100000)
    table['strain_heterogeneity'].append(0)

    table['testnumber'].append("2")
    table['completeness'].append(100)
    table['contamination'].append(0)
    table['N50'].append(100)
    table['length'].append(100000)
    table['strain_heterogeneity'].append(50)

    table['testnumber'].append("3")
    table['completeness'].append(88.2)
    table['contamination'].append(10)
    table['N50'].append(100)
    table['length'].append(100000)
    table['strain_heterogeneity'].append(50)
    df = pd.DataFrame(table)

    for i, row in df.groupby('testnumber'):
        score = drep.d_choose.score_row(row)
        if i == "1":
            assert score == 107.0
        elif i == "2":
            assert score == 107.0
        elif i == "3":
            assert score == 90.2

def test_n50(self):
    '''
    test N50 calculation
    '''
    import drep.d_filter
    genomes = test_utils.load_test_genomes()

    # test a genome with a single scaffold
    genome = [x for x in genomes if 'EC20' in x][0]
    n50 = drep.d_filter.calc_n50(genome)
    assert n50 == 3427276

    # test a real genome
    genome = [x for x in genomes if 'T2' in x][0]
    n50 = drep.d_filter.calc_n50(genome)
    assert n50 == 774663, n50

def test_length_and_n50_ignore_leading_comments(self, tmp_path):
    '''
    ';' comment lines (and blank lines) before the first record are not
    sequence, so they shouldn't change genome length or N50. This includes
    gzipped files.
    '''
    import gzip
    import drep.d_filter
    genomes = test_utils.load_test_genomes()
    genome = [x for x in genomes if 'T2' in x][0]
    with open(genome) as handle:
        plain = handle.read()
    header = ";~schema: https://w3id.org/fair-bioheaders/fhr/v0.6.0\n;~genome: x\n\n"

    headed = str(tmp_path / 'headed.fna')
    with open(headed, 'w') as o:
        o.write(header + plain)
    headed_gz = str(tmp_path / 'headed.fna.gz')
    with gzip.open(headed_gz, 'wt') as o:
        o.write(header + plain)

    for loc in [headed, headed_gz]:
        assert drep.d_filter.calc_fasta_length(loc) == drep.d_filter.calc_fasta_length(genome)
        assert drep.d_filter.calc_n50(loc) == 774663

def test_load_fastani_pandas3_compat(self):
    '''
    Regression test for GitHub issue #299: load_fastani crashes with pandas>=3.0
    because delim_whitespace=True was removed. Use sep=r'\s+' instead.
    '''
    # Minimal fastANI output format: reference query ANI j1 j2 (whitespace-delimited)
    fastani_output = (
        "/path/to/genome_A.fasta\t/path/to/genome_B.fasta\t98.5\t900\t1000\n"
        "/path/to/genome_B.fasta\t/path/to/genome_A.fasta\t98.5\t850\t1000\n"
    )
    with tempfile.NamedTemporaryFile(mode='w', suffix='.txt', delete=False) as f:
        f.write(fastani_output)
        tmp_path = f.name

    try:
        fdb = drep.d_cluster.external.load_fastani(tmp_path)
        assert len(fdb) == 2
        assert set(fdb.columns) == {'reference', 'querry', 'ani', 'alignment_coverage'}
        assert abs(fdb['ani'].iloc[0] - 0.985) < 0.001
    finally:
        os.unlink(tmp_path)
def test_load_genomeInfo_delimiters(self):
    '''
    Regression test for GitHub issue #305: a tab-delimited genomeInfo file was
    parsed as a .csv, mangling the column names, because pandas doesn't raise
    when reading with the wrong delimiter
    '''
    header = ['genome', 'completeness', 'contamination']
    rows = [
        ['Enterococcus_casseliflavus_EC20.fasta', '98.28', '0.0'],
        ['Escherichia_coli_Sakai.fna', '100.0', '1.5'],
    ]

    for sep, suffix in [(',', '.csv'), ('\t', '.tsv'), (';', '.csv')]:
        table = '\n'.join([sep.join(r) for r in [header] + rows]) + '\n'
        with tempfile.NamedTemporaryFile(mode='w', suffix=suffix, delete=False) as f:
            f.write(table)
            tmp_path = f.name

        try:
            Idb = drep.d_filter.load_genomeInfo(tmp_path)
            assert set(Idb.columns) == set(header), (sep, list(Idb.columns))
            assert len(Idb) == 2
            assert Idb['completeness'].tolist() == [98.28, 100.0]
            assert Idb['genome'].tolist()[0] == 'Enterococcus_casseliflavus_EC20.fasta'
        finally:
            os.unlink(tmp_path)

def test_load_genomeInfo_checkm2(self):
    '''
    Raw CheckM2 output (a .tsv with the columns "Name", "Completeness", and
    "Contamination", and with the file extension stripped from the names)
    should work as a genomeInfo file without being converted first (issue #305)
    '''
    quality_report = (
        "Name\tCompleteness\tContamination\tCompleteness_Model_Used\tContig_N50\tGenome_Size\tGC_Content\n"
        "Enterococcus_casseliflavus_EC20\t98.28\t0.0\tNeural Network (Specific Model)\t3427276\t3427276\t0.42\n"
        "Escherichia_coli_Sakai\t100.0\t1.5\tGradient Boost (General Model)\t774663\t5498578\t0.5\n"
    )
    with tempfile.NamedTemporaryFile(mode='w', suffix='.tsv', delete=False) as f:
        f.write(quality_report)
        tmp_path = f.name

    try:
        Idb = drep.d_filter.load_genomeInfo(tmp_path)

        # Columns are translated, and the CheckM2 extras are dropped
        assert set(Idb.columns) == {'genome', 'completeness', 'contamination'}, list(Idb.columns)
        assert Idb['completeness'].tolist() == [98.28, 100.0]

        # The stripped file extensions are added back on
        bdb = pd.DataFrame({
            'genome': ['Enterococcus_casseliflavus_EC20.fasta', 'Escherichia_coli_Sakai.fna'],
            'location': ['/tmp/Enterococcus_casseliflavus_EC20.fasta', '/tmp/Escherichia_coli_Sakai.fna']})
        Tdb = drep.d_filter._validate_genomeInfo(Idb, bdb)
        assert set(Tdb['genome']) == set(bdb['genome'])
        t = Tdb[Tdb['genome'] == 'Escherichia_coli_Sakai.fna']
        assert t['completeness'].tolist()[0] == 100.0
        assert t['contamination'].tolist()[0] == 1.5
    finally:
        os.unlink(tmp_path)

def test_load_genomeInfo_checkm2_allmodels(self):
    '''
    CheckM2 run with --allmodels has no plain "Completeness" column
    '''
    quality_report = (
        "Name\tCompleteness_General\tContamination\tCompleteness_Specific\tCompleteness_Model_Used\n"
        "genome_A\t95.5\t0.0\t98.28\tNeural Network (Specific Model)\n"
    )
    with tempfile.NamedTemporaryFile(mode='w', suffix='.tsv', delete=False) as f:
        f.write(quality_report)
        tmp_path = f.name

    try:
        Idb = drep.d_filter.load_genomeInfo(tmp_path)
        assert set(Idb.columns) == {'genome', 'completeness', 'contamination'}, list(Idb.columns)
        assert Idb['completeness'].tolist() == [95.5]
    finally:
        os.unlink(tmp_path)

def test_load_genomeInfo_checkm1(self):
    '''
    Raw CheckM1 --tab_table output should work as a genomeInfo file too
    '''
    tab_table = (
        "Bin Id\tMarker lineage\tCompleteness\tContamination\tStrain heterogeneity\n"
        "genome_A.fasta\tk__Bacteria (UID203)\t98.28\t0.5\t10.0\n"
    )
    with tempfile.NamedTemporaryFile(mode='w', suffix='.tsv', delete=False) as f:
        f.write(tab_table)
        tmp_path = f.name

    try:
        Idb = drep.d_filter.load_genomeInfo(tmp_path)
        assert set(Idb.columns) == {'genome', 'completeness', 'contamination',
                                    'strain_heterogeneity'}, list(Idb.columns)
        assert Idb['genome'].tolist() == ['genome_A.fasta']
        assert Idb['strain_heterogeneity'].tolist() == [10.0]
    finally:
        os.unlink(tmp_path)

def test_load_genomeInfo_missing_columns(self):
    '''
    A genomeInfo file that dRep can't make sense of should still load, and then
    be rejected by _validate_genomeInfo with a message listing what was found
    '''
    table = "bin\tquality\tjunk\ngenome_A\t98.28\t0.0\n"
    with tempfile.NamedTemporaryFile(mode='w', suffix='.tsv', delete=False) as f:
        f.write(table)
        tmp_path = f.name

    try:
        Idb = drep.d_filter.load_genomeInfo(tmp_path)
        assert list(Idb.columns) == ['bin', 'quality', 'junk']

        bdb = pd.DataFrame({'genome': ['genome_A'], 'location': ['/tmp/genome_A']})
        with pytest.raises(KeyError) as e:
            drep.d_filter._validate_genomeInfo(Idb, bdb)
        assert 'quality' in str(e.value)
    finally:
        os.unlink(tmp_path)

def test_checkm_cmd_works_with_checkm_1_4(self, tmp_path, monkeypatch):
    '''
    CheckM 1.4 removed -f/--tab_table from lineage_wf/taxonomy_wf and dropped
    --pplacer_threads. Don't pass them to the workflow command; only pass
    --pplacer_threads when this CheckM still has it.
    '''
    import drep.d_filter as df
    cmds = []
    monkeypatch.setattr(drep, 'run_cmd', lambda cmd, **kw: cmds.append(cmd))
    monkeypatch.setattr(df, '_checkm_get_exe', lambda: 'checkm')
    monkeypatch.setattr(df.pd, 'read_table', lambda *a, **k: df.pd.DataFrame({'Bin Id': ['g']}))
    genomes = tmp_path / 'faa'
    genomes.mkdir()
    (genomes / 'g.faa').write_text('>a\nM\n')

    for has_pplacer in [True, False]:
        cmds.clear()
        monkeypatch.setattr(df, '_checkm_has_option', lambda exe, c, o: has_pplacer)
        for method in ['lineage_wf', 'taxonomy_wf']:
            df.run_checkM(str(genomes) + '/', str(tmp_path / 'out') + '/', checkM_method=method)
        wf_cmds = [c for c in cmds if c[1] != 'qa']
        qa_cmds = [c for c in cmds if c[1] == 'qa']
        assert len(wf_cmds) == 2 and len(qa_cmds) == 2
        for c in wf_cmds:
            assert '-f' not in c and '--tab_table' not in c
        assert ('--pplacer_threads' in wf_cmds[0]) == has_pplacer
        assert '--pplacer_threads' not in wf_cmds[1]
        # dRep reads the qa table, which still uses -f/--tab_table
        for c in qa_cmds:
            assert '-f' in c and '--tab_table' in c


def test_run_cmd_never_uses_a_shell(tmp_path, monkeypatch):
    '''
    Genome file names come from users' data. A name with shell syntax in it
    (e.g. `bin_$(touch pwned).fna`) must be passed as a plain argument, never
    interpreted by a shell.
    '''
    monkeypatch.chdir(tmp_path)
    evil = 'bin_$(touch pwned)`touch pwned2`;touch pwned3.fna'

    # '>' as second-to-last item sends stdout to a file, without a shell
    out = tmp_path / 'out.txt'
    drep.run_cmd(['echo', evil, '>', str(out)])
    assert out.read_text().strip() == evil

    # A list of commands runs in order
    drep.run_cmd([['echo', 'one', '>', str(tmp_path / 'a')],
                  ['cp', str(tmp_path / 'a'), str(tmp_path / 'b')]])
    assert (tmp_path / 'b').read_text().strip() == 'one'

    assert not any((tmp_path / f).exists() for f in ['pwned', 'pwned2', 'pwned3.fna'])

    # Strings and shell=True are refused rather than run through a shell
    with pytest.raises(TypeError):
        drep.run_cmd('echo hi')
    with pytest.raises(ValueError):
        drep.run_cmd(['echo', 'hi'], shell=True)


def test_animf_cmd_is_argument_lists():
    import drep.d_cluster.external as ext
    evil = '/x/bin_$(touch pwned).fna'
    cmds = ext.gen_animf_cmd('/x/out', '/x/ref.fna', evil)
    assert isinstance(cmds, list) and len(cmds) == 2
    nucmer, filt = cmds
    assert nucmer[0] == 'nucmer' and nucmer[-1] == evil
    assert filt[0] == 'delta-filter' and filt[-2:] == ['>', '/x/out.delta.filtered']


def test_neutral_genome_names_are_not_symlinks(tmp_path, monkeypatch):
    '''
    MUMmer 4's nucmer resolves symlinks and writes the real path into the
    .delta header, so the neutral names must be hard links or copies.
    '''
    import drep.d_cluster.external as ext
    evil = tmp_path / 'bin 2_$(touch pwned).fna'
    evil.write_text('>c\nACGT\n')
    links = ext._neutral_genome_links([str(evil)], str(tmp_path / 'safe'))
    link = links[str(evil)]
    assert os.path.basename(link) == 'genome_0.fasta'
    assert not os.path.islink(link)
    assert open(link).read() == '>c\nACGT\n'

    # Falls back to a copy when a hard link isn't possible
    def no_link(*a):
        raise OSError('cross-device link')
    monkeypatch.setattr(ext.os, 'link', no_link)
    links = ext._neutral_genome_links([str(evil)], str(tmp_path / 'safe2'))
    assert not os.path.islink(links[str(evil)])
    assert open(links[str(evil)]).read() == '>c\nACGT\n'


def test_filter_bdb_zero_thresholds():
    bdb = pd.DataFrame({
        'genome': ['clean.fa', 'contaminated.fa', 'nan_comp.fa'],
        'location': ['/tmp/clean.fa', '/tmp/contaminated.fa', '/tmp/nan_comp.fa'],
    })
    Gdb = pd.DataFrame({
        'genome': ['clean.fa', 'contaminated.fa', 'nan_comp.fa'],
        'completeness': [95.0, 95.0, float('nan')],
        'contamination': [0.0, 15.0, 0.0],
    })

    # contamination=0.0 must still filter out contaminated genomes (0.0 == False in Python)
    kept = drep.d_filter.filter_bdb(bdb, Gdb, completeness=75.0, contamination=0.0)
    assert kept['genome'].tolist() == ['clean.fa']

    # completeness=0.0 must still apply the completeness threshold
    kept_zero_comp = drep.d_filter.filter_bdb(bdb, Gdb, completeness=0.0, contamination=0.0)
    assert kept_zero_comp['genome'].tolist() == ['clean.fa']

    # Passing False (or omitting) still disables the filter
    unfiltered = drep.d_filter.filter_bdb(bdb, Gdb, completeness=False, contamination=False)
    assert unfiltered['genome'].tolist() == ['clean.fa', 'contaminated.fa', 'nan_comp.fa']
