import os
import glob
import shutil
import pandas as pd
import importlib
import logging
import pytest

import tests.test_utils as test_utils

import drep
from drep import argumentParser
from drep.controller import Controller
from drep.WorkDirectory import WorkDirectory
from drep.d_bonus import find_program

class Empty():
    pass

@pytest.fixture()
def self():
    # Set up
    self = Empty()
    self.genomes = test_utils.load_test_genomes()
    self.broken_genome = test_utils.load_broken_genome()
    self.wd_loc = test_utils.load_test_wd_loc()
    self.test_dir = test_utils.load_random_test_dir()
    self.s_wd_loc = test_utils.load_solutions_wd()

    if os.path.isdir(self.test_dir):
        shutil.rmtree(self.test_dir)

    if os.path.isdir(self.wd_loc):
        shutil.rmtree(self.wd_loc, ignore_errors=True)
    if not os.path.isdir(self.test_dir):
        os.mkdir(self.test_dir)

    importlib.reload(logging)

    yield self

    # Teardown
    logging.shutdown()
    # if os.path.isdir(self.wd_loc):
    #     shutil.rmtree(self.wd_loc)
    # if os.path.isdir(self.test_dir):
    #     shutil.rmtree(self.test_dir)

# class test_cluster():
#     def __init__(self):
#         pass
#
#     def setUp(self):
#         self.genomes = test_utils.load_test_genomes()
#         self.broken_genome = test_utils.load_broken_genome()
#         self.wd_loc = test_utils.load_test_wd_loc()
#         self.test_dir = test_utils.load_random_test_dir()
#         self.s_wd_loc = test_utils.load_solutions_wd()
#
#         if os.path.isdir(self.test_dir):
#             shutil.rmtree(self.test_dir)
#
#         if os.path.isdir(self.wd_loc):
#             shutil.rmtree(self.wd_loc, ignore_errors=True)
#         if not os.path.isdir(self.test_dir):
#             os.mkdir(self.test_dir)
#
#         importlib.reload(logging)
#
#     def tearDown(self):
#         logging.shutdown()
#         if os.path.isdir(self.wd_loc):
#             shutil.rmtree(self.wd_loc)
#         if os.path.isdir(self.test_dir):
#             shutil.rmtree(self.test_dir)
#
#     def run(self):
#         # self.setUp()
#         # self.test_all_vs_all_mash()
#         # self.tearDown()
#         #
#         # self.setUp()
#         # self.test_list_genome_load()
#         # self.tearDown()
#         #
#         # self.setUp()
#         # self.test_all_vs_all_mash()
#         # self.tearDown()
#         #
#         # self.setUp()
#         # self.test_cluster_mash_database()
#         # self.tearDown()
#         #
#         # # self.setUp()
#         # # self.time_compare_genomes()
#         # # self.tearDown()
#         #
#         # self.setUp()
#         # self.test_goANI()
#         # self.tearDown()
#         #
#         # self.setUp()
#         # self.test_goANI2()
#         # self.tearDown()
#         #
#         # self.setUp()
#         # self.test_fastANI()
#         # self.tearDown()
#         #
#         # self.setUp()
#         # self.test_compare_genomes()
#         # self.tearDown()
#
#         self.setUp()
#         self.test_genome_hierarchical_clustering()
#         self.tearDown()
#
#         self.setUp()
#         self.functional_test_4()
#         self.tearDown()
#
#         self.setUp()
#         self.functional_test_3()
#         self.tearDown()
#
#         self.setUp()
#         self.functional_test_2()
#         self.tearDown()
#
#         self.setUp()
#         self.functional_test_1()
#         self.tearDown()
#
#         self.setUp()
#         self.skipsecondary_test()
#         self.tearDown()

def test_list_genome_load(self):
    '''
    Test inputting a list of genomes via a text file
    '''
    bdb = drep.d_cluster.utils.load_genomes(self.genomes)
    data_folder = self.test_dir

    # Make the list of genomes
    if not os.path.exists(data_folder):
        os.mkdir(data_folder)
    genome_loc = os.path.join(data_folder, 'genomes.txt')
    with open(genome_loc, 'w') as o:
        for i, row in bdb.iterrows():
            o.write(row['location'] + '\n')

    # Test it out
    wd_loc  = self.wd_loc
    s_wd_loc = self.s_wd_loc

    # args = argumentParser.parse_args(['cluster',wd_loc,'--S_algorithm',\
    #     'fastANI','-g',genome_loc])
    # controller = Controller()
    # controller.parseArguments(args)
    args = argumentParser.parse_args(['dereplicate', wd_loc, '--S_algorithm', 'fastANI', '-g', genome_loc, '-sa', '0.99'])
    kwargs = vars(args)
    # del kwargs['genomes']
    # drep.d_cluster.d_cluster_wrapper(wd_loc, **kwargs)
    drep.d_cluster.controller.d_cluster_wrapper(wd_loc, **kwargs)

    # Verify
    Swd = WorkDirectory(s_wd_loc)
    wd   = WorkDirectory(wd_loc)

    # Confirm Cdb.csv is correct
    db1 = Swd.get_db('Cdb')
    del db1['comparison_algorithm']
    db2 =  wd.get_db('Cdb')
    del db2['comparison_algorithm']
    assert test_utils.compare_dfs(db1, db2), "{0} is not the same!".format('Cdb')

    Ndb = drep.d_cluster.compare_utils.compare_genomes(bdb, 'fastANI', data_folder)
    db = Ndb[(Ndb['reference'] == 'Enterococcus_faecalis_T2.fna')\
        & (Ndb['querry'] == 'Enterococcus_casseliflavus_EC20.fasta')]

    assert (db['ani'].tolist()[0] > 0.7) & (db['ani'].tolist()[0] < 0.8)

def test_genome_hierarchical_clustering(self):
    '''
    Test d_cluster.test_genome_hierarchical_clustering
    '''
    wdS = drep.WorkDirectory.WorkDirectory(self.s_wd_loc)
    Ndb = wdS.get_db('Ndb')

    # Run clustering on Ndb
    Cdb, c2ret = drep.d_cluster.utils._cluster_Ndb(Ndb, comp_method='ANImf')
    g2c = Cdb.set_index('genome')['secondary_cluster'].to_dict()
    assert g2c['Enterococcus_faecalis_T2.fna'] != g2c['Enterococcus_faecalis_TX0104.fa']
    assert g2c['Enterococcus_faecalis_T2.fna'] == g2c['Enterococcus_faecalis_YI6-1.fna']

    # Make sure storage is correct
    wd = drep.WorkDirectory.WorkDirectory(self.wd_loc)
    wd.store_special('secondary_linkages', c2ret)
    wd.load_cached()
    got = wd.get_cluster('secondary_linkage_cluster_1')
    assert len(got) == 3

def test_compare_genomes(self):
    '''
    Test d_cluster.compare_genomes
    '''
    bdb = drep.d_cluster.utils.load_genomes(self.genomes)
    data_folder = self.test_dir

    # Try gANI
    loc, works = drep.d_bonus.find_program('ANIcalculator')
    if works:
        p_folder = os.path.join(data_folder, 'prodigal')
        #print(p_folder)
        Ndb = drep.d_cluster.compare_utils.compare_genomes(bdb, 'gANI', data_folder, \
                                                           prod_folder = p_folder)
        db = Ndb[(Ndb['reference'] == 'Enterococcus_faecalis_T2.fna')\
            & (Ndb['querry'] == 'Enterococcus_casseliflavus_EC20.fasta')]

        assert (db['ani'].tolist()[0] > 0.7) & (db['ani'].tolist()[0] < 0.75)

    # Try ANImf
    Ndb = drep.d_cluster.compare_utils.compare_genomes(bdb, 'ANImf', data_folder)
    db = Ndb[(Ndb['reference'] == 'Enterococcus_faecalis_T2.fna')\
        & (Ndb['querry'] == 'Enterococcus_casseliflavus_EC20.fasta')]
    assert (db['ani'].tolist()[0] > 0.85) & (db['ani'].tolist()[0] < 0.86)

    # Try ANIn
    Ndb = drep.d_cluster.compare_utils.compare_genomes(bdb, 'ANIn', data_folder)
    db = Ndb[(Ndb['reference'] == 'Enterococcus_faecalis_T2.fna')\
        & (Ndb['querry'] == 'Enterococcus_casseliflavus_EC20.fasta')]
    assert (db['ani'].tolist()[0] > 0.85) & (db['ani'].tolist()[0] < 0.86)

@pytest.mark.requires_nsimscan
def test_goANI(self):
    '''
    Test goANI
    '''
    import time

    bdb = drep.d_cluster.utils.load_genomes(self.genomes)
    data_folder = self.test_dir

    # Copy over prodigal
    self.s_wd_loc = test_utils.load_solutions_wd()
    p_folder = os.path.join(data_folder, 'data/prodigal/')
    shutil.copytree(os.path.join(self.s_wd_loc, 'data/prodigal'), \
        p_folder)

    # Try goANI
    p_folder = os.path.join(data_folder, 'data/prodigal/')
    Ndb = drep.d_cluster.compare_utils.compare_genomes(bdb, 'goANI', data_folder, \
                                                       prod_folder = p_folder)
    db = Ndb[(Ndb['reference'] == 'Enterococcus_faecalis_T2.fna')\
        & (Ndb['querry'] == 'Enterococcus_casseliflavus_EC20.fasta')]

    assert (db['ani'].tolist()[0] > 0.7) & (db['ani'].tolist()[0] < 0.8)

@pytest.mark.requires_nsimscan
def test_goANI2(self):
    '''
    Test goANI in the case where the genomes share no genes
    '''
    import time

    bdb = drep.d_cluster.utils.load_genomes(self.genomes)
    data_folder = self.test_dir

    # Copy over prodigal
    self.s_wd_loc = test_utils.load_solutions_wd()
    p_folder = os.path.join(data_folder, 'data/prodigal/')
    shutil.copytree(os.path.join(self.s_wd_loc, 'data/prodigal'), \
        p_folder)

    # Remove all but one gene in one of the prodigal files
    p_folder = os.path.join(data_folder, 'data/prodigal/')
    for f in glob.glob(p_folder + '*'):
        if 'Escherichia_coli_Sakai.fna.fna' in f:
            new_file = open(f + '.2', 'w')
            old_file = open(f, 'r')
            j = 0
            for line in old_file.readlines():
                if ((line[0] == '>') & (j != 0)):
                    break
                j += 1
                new_file.write(line.strip() + '/')
            new_file.close()
            old_file.close()
            os.remove(f)
            shutil.copy(f + '.2', f)

    # Try goANI
    p_folder = os.path.join(data_folder, 'data/prodigal/')
    Ndb = drep.d_cluster.compare_utils.compare_genomes(bdb, 'goANI', data_folder, \
                                                       prod_folder = p_folder)
    db = Ndb[(Ndb['reference'] == 'Enterococcus_faecalis_T2.fna')\
        & (Ndb['querry'] == 'Enterococcus_casseliflavus_EC20.fasta')]

    assert (db['ani'].tolist()[0] > 0.7) & (db['ani'].tolist()[0] < 0.8)

def test_fastANI(self):
    '''
    Test fastANI
    '''
    bdb = drep.d_cluster.utils.load_genomes(self.genomes)
    data_folder = self.test_dir

    Ndb = drep.d_cluster.compare_utils.compare_genomes(bdb, 'fastANI', data_folder)

    pd.set_option('display.width', None)  # Do not wrap the display
    print(Ndb)

    db = Ndb[(Ndb['reference'] == 'Enterococcus_faecalis_T2.fna')\
        & (Ndb['querry'] == 'Enterococcus_casseliflavus_EC20.fasta')]

    assert (db['ani'].tolist()[0] > 0.7) & (db['ani'].tolist()[0] < 0.8)

def test_skani(self):
    '''
    Test skani
    '''
    bdb = drep.d_cluster.utils.load_genomes(self.genomes)
    data_folder = self.test_dir

    # Run normal
    Ndb = drep.d_cluster.compare_utils.compare_genomes(bdb, 'skani', data_folder)
    pd.set_option('display.width', None)  # Do not wrap the display
    print(Ndb)

    db = Ndb[(Ndb['reference'] == 'Enterococcus_faecalis_T2.fna')\
        & (Ndb['querry'] == 'Enterococcus_casseliflavus_EC20.fasta')]

    assert (db['ani'].tolist()[0] > 0.8) & (db['ani'].tolist()[0] < 0.9)

    # Run with slow
    Ndb = drep.d_cluster.compare_utils.compare_genomes(bdb, 'skani', data_folder, skani_extra='--slow')

    db = Ndb[(Ndb['reference'] == 'Enterococcus_faecalis_T2.fna') \
             & (Ndb['querry'] == 'Enterococcus_casseliflavus_EC20.fasta')]

    assert (db['ani'].tolist()[0] > 0.7) & (db['ani'].tolist()[0] < 0.8)

def test_skani_alignment_coverage_is_fraction_not_percent(self):
    '''
    Regression test: skani reports aligned fractions as percentages, but dRep
    compares alignment_coverage against cov_thresh on a 0-1 scale (see
    make_linkage_Ndb). If the conversion is dropped the coverage filter silently
    stops working, and distantly related genomes sharing a small conserved
    region get merged.
    '''
    bdb = drep.d_cluster.utils.load_genomes(self.genomes)
    Ndb = drep.d_cluster.compare_utils.compare_genomes(bdb, 'skani', self.test_dir)

    assert Ndb['alignment_coverage'].between(0, 1).all(), \
        "skani alignment_coverage must be a 0-1 fraction, not a percent"

    # E. casseliflavus and E. faecalis align over only ~1% of their genomes, so
    # a demanding coverage threshold must keep them in separate clusters.
    Cdb, _ = drep.d_cluster.cluster_utils.genome_hierarchical_clustering(
        Ndb, S_ani=0.85, cov_thresh=0.5, comp_method='skani', cluster='X')
    g2c = Cdb.set_index('genome')['secondary_cluster'].to_dict()
    assert g2c['Enterococcus_casseliflavus_EC20.fasta'] != g2c['Enterococcus_faecalis_T2.fna']

@pytest.mark.skip(reason="You don't need to run this")
def test_time_compare_genomes(self):
    '''
    Time d_cluster.compare_genomes
    '''
    import time

    bdb = drep.d_cluster.utils.load_genomes(self.genomes)
    data_folder = self.test_dir

    for method in ['fastANI', 'ANIn', 'ANImf']:
        # Try ANImf
        start = time.time()
        Ndb = drep.d_cluster.compare_utils.compare_genomes(bdb, method, data_folder, processors=1)
        db = Ndb[(Ndb['reference'] == 'Enterococcus_faecalis_T2.fna')\
            & (Ndb['querry'] == 'Enterococcus_casseliflavus_EC20.fasta')]
        assert (db['ani'].tolist()[0] > 0.7) & (db['ani'].tolist()[0] < 0.9)
        end = time.time()

        comps = len(bdb) * len(bdb)
        print("{1} time: {0:.2f} seconds for {2} comparisons ({3:.2f} seconds per comparison)".format(end-start, method, comps, (end-start)/comps))

@pytest.mark.requires_mummer
def test_all_vs_all_mash(self):
    '''
    Test d_cluster.all_vs_all_MASH
    '''
    bdb = drep.d_cluster.utils.load_genomes(self.genomes)
    bdb = drep.d_filter._add_lengthN50(bdb, bdb)
    data_folder = self.test_dir

    # Run it under normal conditions
    Mdb, Cdb, cluster_ret = drep.d_cluster.compare_utils.all_vs_all_MASH(bdb, data_folder)
    assert len(Mdb) == 25
    db = Mdb[(Mdb['genome1'] == 'Enterococcus_faecalis_YI6-1.fna') & \
        (Mdb['genome2'] == 'Enterococcus_faecalis_TX0104.fa')]

    d = float(db['dist'].tolist()[0])
    assert (d > .01) & (d < .02)
    assert len(glob.glob(data_folder + '/MASH_files/sketches/*')) == 1
    assert len(glob.glob(data_folder + '/MASH_files/sketches/*/*')) == 7

    # Start over
    shutil.rmtree(self.test_dir)
    os.mkdir(self.test_dir)

    # Run it under reduced chuck size
    Mdb, Cdb, cluster_ret = drep.d_cluster.compare_utils.all_vs_all_MASH(bdb, data_folder, primary_chunksize=2, multiround_primary_clustering=True)

    assert len(Mdb) != 25
    db = Mdb[(Mdb['genome1'] == 'Enterococcus_faecalis_YI6-1.fna') & \
        (Mdb['genome2'] == 'Enterococcus_faecalis_TX0104.fa')]
    d = float(db['dist'].tolist()[0])
    assert (d > .01) & (d < .02)
    assert len(glob.glob(data_folder + '/MASH_files/sketches/*')) == 3
    assert len(glob.glob(data_folder + '/MASH_files/sketches/*/*')) == 11

def test_cluster_mash_database(self):
    '''
    Test d_cluster.cluster_mash_database
    '''
    wdS = drep.WorkDirectory.WorkDirectory(self.s_wd_loc)
    Mdb = wdS.get_db('Mdb')

    # Make sure clustering is correct
    Cdb, cluster_ret = drep.d_cluster.compare_utils.cluster_mash_database(Mdb)
    g2c = Cdb.set_index('genome')['primary_cluster'].to_dict()
    assert g2c['Enterococcus_faecalis_T2.fna'] == g2c['Enterococcus_faecalis_TX0104.fa']
    assert g2c['Enterococcus_faecalis_T2.fna'] != g2c['Enterococcus_casseliflavus_EC20.fasta']

    # Make sure storage is correct
    wd = drep.WorkDirectory.WorkDirectory(self.wd_loc)
    wd.store_special('primary_linkage', cluster_ret)
    wd.load_cached()
    got = wd.get_cluster('primary_linkage')
    assert len(got) == 3

def test_cluster_functional_1(self):
    '''
    Cluster the 5 genomes using default settings
    '''
    genomes = self.genomes
    wd_loc  = self.wd_loc
    s_wd_loc = self.s_wd_loc

    args = argumentParser.parse_args(['dereplicate', wd_loc, '--S_algorithm', 'ANImf', '-sa', '0.99', '-g'] + genomes)
    kwargs = vars(args)
    drep.d_cluster.controller.d_cluster_wrapper(wd_loc, **kwargs)

    # args = argumentParser.parse_args(['cluster',wd_loc,'-g']+genomes)
    # controller = Controller()
    # controller.parseArguments(args)

    # Verify
    Swd = WorkDirectory(s_wd_loc)
    wd   = WorkDirectory(wd_loc)

    # Confirm Cdb.csv is correct
    db1 = Swd.get_db('Cdb')
    db2 =  wd.get_db('Cdb')

    assert test_utils.compare_dfs(db1, db2), "{0} is not the same!".format('Cdb')

def test_cluster_functional_2(self):
    '''
    Cluster the 5 genomes using gANI
    '''
    genomes = self.genomes
    wd_loc  = self.wd_loc
    s_wd_loc = self.s_wd_loc

    # Make sure gANI is installed
    loc, works = find_program('ANIcalculator')
    if (loc == None or works == False):
        print('Cannot locate the program {0}- skipping related tests'\
            .format('ANIcalculator (for gANI)'))
        return

    args = argumentParser.parse_args(['cluster',wd_loc,'--S_algorithm',\
        'gANI','-g']+genomes)
    controller = Controller()
    controller.parseArguments(args)

    # Verify
    Swd = WorkDirectory(s_wd_loc)
    wd   = WorkDirectory(wd_loc)

    # Confirm Cdb.csv is correct
    db1 = Swd.get_db('Cdb')
    del db1['comparison_algorithm']
    db2 =  wd.get_db('Cdb')
    del db2['comparison_algorithm']
    assert test_utils.compare_dfs(db1, db2), "{0} is not the same!".format('Cdb')

def test_cluster_functional_3(self):
    '''
    Cluster the 5 genomes using ANImf
    '''

    genomes = self.genomes
    wd_loc  = self.wd_loc
    s_wd_loc = self.s_wd_loc

    # args = argumentParser.parse_args(['cluster',wd_loc,'--S_algorithm',\
    #     'ANImf','-g']+genomes)
    # controller = Controller()
    # controller.parseArguments(args)

    args = argumentParser.parse_args(['dereplicate',wd_loc,'--S_algorithm', 'ANImf', '-sa', '0.99', '-g']+genomes)
    kwargs = vars(args)
    drep.d_cluster.controller.d_cluster_wrapper(wd_loc, **kwargs)

    # Verify
    Swd = WorkDirectory(s_wd_loc)
    wd   = WorkDirectory(wd_loc)

    # Confirm Cdb.csv is correct
    db1 = Swd.get_db('Cdb')
    del db1['comparison_algorithm']
    db2 =  wd.get_db('Cdb')
    del db2['comparison_algorithm']
    assert test_utils.compare_dfs(db1, db2), "{0} is not the same!".format('Cdb')

def test_cluster_functional_4(self):
    '''
    Cluster the 5 genomes using fastANI
    '''

    genomes = self.genomes
    wd_loc  = self.wd_loc
    s_wd_loc = self.s_wd_loc

    args = argumentParser.parse_args(['dereplicate',wd_loc,'--S_algorithm',\
        'fastANI', '-sa', '0.99', '-g']+genomes)
    # controller = Controller()
    # controller.parseArguments(args)
    # args = argumentParser.parse_args(['dereplicate', wd_loc, '--S_algorithm', 'ANImf', '-g'] + genomes)

    kwargs = vars(args)
    drep.d_cluster.controller.d_cluster_wrapper(wd_loc, **kwargs)

    # Verify
    Swd = WorkDirectory(s_wd_loc)
    wd   = WorkDirectory(wd_loc)

    # Confirm Cdb.csv is correct
    db1 = Swd.get_db('Cdb')
    del db1['comparison_algorithm']
    db2 =  wd.get_db('Cdb')
    del db2['comparison_algorithm']
    assert test_utils.compare_dfs(db1, db2), "{0} is not the same!".format('Cdb')

def test_cluster_functional_5(self):
    '''
    Cluster the 5 genomes using skani
    '''

    genomes = self.genomes
    wd_loc  = self.wd_loc
    s_wd_loc = self.s_wd_loc

    args = argumentParser.parse_args(['dereplicate',wd_loc,'--S_algorithm',\
        'skani', '-sa', '0.99', '-g']+genomes)
    # controller = Controller()
    # controller.parseArguments(args)
    # args = argumentParser.parse_args(['dereplicate', wd_loc, '--S_algorithm', 'ANImf', '-g'] + genomes)

    kwargs = vars(args)
    drep.d_cluster.controller.d_cluster_wrapper(wd_loc, **kwargs)

    # Verify
    Swd = WorkDirectory(s_wd_loc)
    wd   = WorkDirectory(wd_loc)

    # Confirm Cdb.csv is correct
    db1 = Swd.get_db('Cdb')
    del db1['comparison_algorithm']
    db2 =  wd.get_db('Cdb')
    del db2['comparison_algorithm']
    assert test_utils.compare_dfs(db1, db2), "{0} is not the same!".format('Cdb')

def test_skipsecondary(self):
    genomes = self.genomes
    wd_loc  = self.wd_loc
    s_wd_loc = self.s_wd_loc

    args = argumentParser.parse_args(['dereplicate',wd_loc,'-g'] +genomes \
            + ['--SkipSecondary'])
    # controller = Controller()
    # controller.parseArguments(args)

    kwargs = vars(args)
    drep.d_cluster.controller.d_cluster_wrapper(wd_loc, **kwargs)

    # Verify
    Swd = WorkDirectory(s_wd_loc)
    wd   = WorkDirectory(wd_loc)

    # Confirm Mdb.csv is correct
    db1 = Swd.get_db('Mdb')
    db2 =  wd.get_db('Mdb')
    #assert compare_dfs(db1, db2), "{0} is not the same!".format('Mdb')

    # Confirm Ndb.csv doesn't exist
    db2 = wd.get_db('Ndb')
    assert db2.empty, 'Ndb is not empty'

def test_mash_primary_algorithm(self):
    '''
    skani is the default primary algorithm, so exercise the MASH path explicitly
    to make sure it still works.
    '''
    genomes = self.genomes
    wd_loc  = self.wd_loc

    os.makedirs(os.path.join(wd_loc, 'data'), exist_ok=True)

    args = argumentParser.parse_args(['dereplicate', wd_loc, '--primary_algorithm', 'MASH',
                                      '-g'] + genomes)
    kwargs = vars(args)
    drep.d_cluster.controller.d_cluster_wrapper(wd_loc, **kwargs)

    wd = WorkDirectory(wd_loc)
    Cdb = wd.get_db('Cdb')
    assert 'genome' in Cdb.columns
    assert 'primary_cluster' in Cdb.columns
    assert len(Cdb) > 0

    # The MASH Mdb is the dense pairwise table (no alignment fractions), so
    # secondary must NOT try to reuse it as if it were skani edges
    Mdb = wd.get_db('Mdb')
    assert 'alignment_coverage' not in Mdb.columns

    # E. faecalis genomes should land in one primary cluster, apart from E. coli
    g2c = Cdb.set_index('genome')['primary_cluster'].to_dict()
    assert g2c['Enterococcus_faecalis_T2.fna'] == g2c['Enterococcus_faecalis_TX0104.fa']
    assert g2c['Enterococcus_faecalis_T2.fna'] != g2c['Escherichia_coli_Sakai.fna']
def test_cluster_colors_are_deterministic_and_cycled():
    '''
    Cluster colors exist to tell neighbouring clusters apart, not to identify a
    cluster. Cycle a small palette rather than giving each cluster its own shade,
    and do it deterministically -- the old implementation shuffled an unseeded
    colormap, so the same analysis produced different colors every run.
    '''
    from drep.d_analyze import gen_color_dictionary, CLUSTER_COLORS

    n2c = {f'g{i}': i for i in range(1, 8)}
    names = list(n2c)
    d = gen_color_dictionary(names, n2c)

    # only palette colors are used
    assert set(d.values()) <= set(CLUSTER_COLORS)
    # adjacent clusters are always distinguishable
    for i in range(1, 7):
        assert d[f'g{i}'] != d[f'g{i+1}'], f"clusters {i} and {i+1} share a color"
    # same input -> same colors, every time
    assert gen_color_dictionary(names, n2c) == d

def test_cluster_colors_handle_secondary_cluster_names():
    '''Secondary clusters are named like "2_10"; sorting must be numeric.'''
    from drep.d_analyze import gen_color_dictionary, CLUSTER_COLORS

    n2c = {'a': '2_1', 'b': '2_2', 'c': '2_10'}
    d = gen_color_dictionary(list(n2c), n2c)
    assert set(d.values()) <= set(CLUSTER_COLORS)
    # 2_1, 2_2, 2_10 are consecutive, so they must all differ (palette has 3)
    assert len({d['a'], d['b'], d['c']}) == 3


def _unreadable_copy(genome, test_dir):
    '''
    Copy of a test genome with a stray first line, so skani can't read it
    (Mash still can: it skips anything before the first '>').
    '''
    loc = os.path.join(test_dir, 'unreadable_genome.fna')
    with open(genome) as i, open(loc, 'w') as o:
        o.write('this line is not FASTA\n')
        o.write(i.read())
    return loc


def _run_cluster_logging_errors(args, wd_loc, caplog):
    with caplog.at_level(logging.ERROR):
        drep.d_cluster.controller.d_cluster_wrapper(wd_loc, **vars(args))
    return [r.getMessage() for r in caplog.records if r.levelno >= logging.ERROR]


def test_genome_skani_cannot_read_logs_error_primary(self, caplog):
    '''
    skani skips a genome it can't read and exits 0. With sparse primary
    clustering that genome becomes a primary cluster of its own; dRep should
    keep going but log an error that names it.
    '''
    sakai = [g for g in self.genomes if 'Sakai' in g][0]
    genomes = self.genomes + [_unreadable_copy(sakai, self.test_dir)]
    args = argumentParser.parse_args(['compare', self.wd_loc, '-g'] + genomes)
    errors = _run_cluster_logging_errors(args, self.wd_loc, caplog)
    assert any('1 of 6 genomes are missing from the primary skani results: unreadable_genome.fna' in e
               and 'keeps going' in e for e in errors), errors

    Cdb = drep.WorkDirectory.WorkDirectory(self.wd_loc).get_db('Cdb')
    assert len(Cdb) == 6
    pc = Cdb.set_index('genome').loc['unreadable_genome.fna', 'primary_cluster']
    assert (Cdb['primary_cluster'] == pc).sum() == 1


def test_genome_skani_cannot_read_logs_error_secondary(self, caplog):
    '''
    With Mash primary clustering and skani secondary, a genome skani can't read
    used to vanish from Cdb with no warning. Now it's kept as a secondary
    cluster of its own, with an error in the log.
    '''
    sakai = [g for g in self.genomes if 'Sakai' in g][0]
    genomes = self.genomes + [_unreadable_copy(sakai, self.test_dir)]
    args = argumentParser.parse_args(['compare', self.wd_loc, '--primary_algorithm', 'MASH',
                                      '-g'] + genomes)
    errors = _run_cluster_logging_errors(args, self.wd_loc, caplog)
    assert any('missing from the secondary clustering (skani) results: unreadable_genome.fna' in e
               for e in errors), errors

    Cdb = drep.WorkDirectory.WorkDirectory(self.wd_loc).get_db('Cdb').set_index('genome')
    assert len(Cdb) == 6
    # Same primary cluster as the Sakai it was copied from, but its own secondary cluster
    sakai_name = os.path.basename(sakai)
    assert Cdb.loc['unreadable_genome.fna', 'primary_cluster'] == Cdb.loc[sakai_name, 'primary_cluster']
    assert (Cdb['secondary_cluster'] == Cdb.loc['unreadable_genome.fna', 'secondary_cluster']).sum() == 1


def test_singleton_genome_skani_cannot_read_logs_error_secondary(self, caplog):
    '''
    Same, but the unreadable genome is alone in its primary cluster, so skani
    writes no output at all for that cluster. This used to crash with a
    FileNotFoundError.
    '''
    ec20 = [g for g in self.genomes if 'EC20' in g][0]
    genomes = [g for g in self.genomes if 'EC20' not in g] + [_unreadable_copy(ec20, self.test_dir)]
    args = argumentParser.parse_args(['compare', self.wd_loc, '--primary_algorithm', 'MASH',
                                      '-g'] + genomes)
    errors = _run_cluster_logging_errors(args, self.wd_loc, caplog)
    assert any('missing from the secondary clustering (skani) results: unreadable_genome.fna' in e
               for e in errors), errors

    Cdb = drep.WorkDirectory.WorkDirectory(self.wd_loc).get_db('Cdb').set_index('genome')
    assert len(Cdb) == 5
    assert Cdb.loc['unreadable_genome.fna', 'secondary_cluster'].endswith('_1')


# Not marked requires_mummer: this must run in CI, whatever the MUMmer version
@pytest.mark.skipif(shutil.which('nucmer') is None, reason="needs MUMmer (nucmer)")
@pytest.mark.parametrize('method', ['ANImf', 'ANIn'])
def test_mummer_genome_name_with_shell_syntax(self, monkeypatch, method):
    '''
    Regression test for GitHub issue #318: ANImf built "nucmer ...; delta-filter
    ..." as one string and ran it through a shell, so a genome named
    `bin2_$(touch drep_poc.txt).fna` ran `touch`. The name must be treated as a
    plain file name. ANIn gave the name to MUMmer 3's nucmer, which itself uses
    a shell (#324).
    '''
    monkeypatch.chdir(self.test_dir)
    sakai = [g for g in self.genomes if 'Sakai' in g][0]
    evil = os.path.join(self.test_dir, 'bin2_$(touch drep_poc.txt).fna')
    shutil.copy(sakai, evil)

    args = argumentParser.parse_args(['compare', self.wd_loc, '--SkipMash', '--S_algorithm', method,
                                      '-g', sakai, evil])
    drep.d_cluster.controller.d_cluster_wrapper(self.wd_loc, **vars(args))

    assert not os.path.exists(os.path.join(self.test_dir, 'drep_poc.txt'))
    Ndb = drep.WorkDirectory.WorkDirectory(self.wd_loc).get_db('Ndb')
    pair = Ndb[(Ndb['reference'] == os.path.basename(sakai)) & (Ndb['querry'] == os.path.basename(evil))]
    assert len(pair) == 1 and pair['ani'].iloc[0] > 0.99
