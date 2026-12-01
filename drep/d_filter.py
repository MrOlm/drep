#!/usr/bin/env python3
'''
d_filter - a subset of drep

Filter genomes based on genome length or quality. Also can run prodigal and checkM
'''

import logging
import glob
import gzip
import pandas as pd
import os
import subprocess
import sys

import drep
import drep.WorkDirectory
import drep.d_cluster
import drep.d_choose
import drep.d_bonus

def d_filter_wrapper(wd, **kwargs):
    '''
    Controller for the dRep filter operation

    Args:
        wd (WorkDirectory): The current workDirectory
        **kwargs: Command line arguments

    Keyword Args:
        genomes: genomes to filter in .fasta format
        genomeInfo: location of .csv or .tsv file with the columns: ["genome"(basename of .fasta file of that genome), "completeness"(0-100 value for completeness of the genome), "contamination"(0-100 value of the contamination of the genome)]

        processors: Threads to use with checkM / prodigal
        overwrite: Overwrite existing data in the work folder
        debug: If True, make extra output when running external scripts

        length: minimum genome length when filtering
        completeness: minimum genome completeness when filtering
        contamination: maximum genome contamination when filtering

        ignoreGenomeQuality: Don't run checkM or do any quality-based filtering (not recommended)
        checkM_method: Either lineage_wf (more accurate) or taxonomy_wf (faster)

    Returns:
        Nothing: stores Bdb.csv, Chdb.csv, and GenomeInfo.csv in the work directory
    '''
    # Load the WorkDirectory.
    logging.debug("Loading work directory in filter")
    workDirectory = drep.WorkDirectory.WorkDirectory(wd)
    logging.debug(str(workDirectory))
    wd = workDirectory

    # Validate arguments
    logging.debug("Validating filter arguments")
    _validate_arguments(workDirectory, **kwargs)

    # Get the thing to filter - bdb (columns = genome, location)
    if wd.hasDb('Bdb'):
        logging.info("Will filter Bdb")
        bdb = wd.get_db('Bdb')
    else:
        logging.info("Will filter the genome list")
        bdb = drep.d_cluster.utils.load_genomes(kwargs['genomes'])

    # Quick sanity check
    sanity_check(bdb)

    # Calculate the length and N50 of all genomes
    logging.info("Calculating genome info of genomes")
    Gdb = calc_genome_info(bdb['location'].tolist())

    # Filter by size if need be
    if kwargs.get('length', 0) > 1:
        logging.debug("Filtering genomes by size")
        bdb = _filter_bdb_length(bdb, Gdb, kwargs['length'])

    # Get comp/con information
    if kwargs.get('ignoreGenomeQuality', False):
        logging.debug("Skipping all quality-based filtering")

    else:
        Gdb = _get_run_genomeInfo(wd, bdb, **kwargs)

    # Filter
    if not kwargs.get('ignoreGenomeQuality', False):
        logging.debug("Filtering genomes")
        bdb = filter_bdb(bdb, Gdb, **kwargs)

    # Save Bdb and genomeInfo
    logging.debug("Storing resulting files")

    workDirectory.store_db(bdb, 'Bdb')
    if not kwargs.get('ignoreGenomeQuality', False):
        workDirectory.store_db(Gdb, 'genomeInfo')

def sanity_check(bdb, **kwargs):
    """
    Make sure there are no duplicate names or anything

    Args:
        bdb:

    Returns:

    """
    # Check for duplicated genome names
    dupped = [g for g, c in bdb['genome'].value_counts().to_dict().items() if c > 1]
    if len(dupped) > 0:
        logging.error("You have duplicate genome basenames! This doesn't work for dRep; each basename needs to be unique. Here are you problem genomes:")
        logging.error(bdb[bdb['genome'].isin(dupped)].sort_values('genome'))
        raise Exception

    # Report number of input genomes
    logging.info(f"{len(bdb):,} genomes were input to dRep")

    # Make a suggestion about greedy?
    pc =  kwargs.get('primary_chunksize', None)
    if pc is not None:
        mc = kwargs.get('multiround_primary_clustering', False)
        if (len(bdb) > pc) & (mc == False):
            logging.info(f"Hey! You have {len(bdb)} genomes and arent using greedy algorithms. See https://drep.readthedocs.io/en/latest/choosing_parameters.html#using-greedy-algorithms for info on how to make your run faster")

    # If you mc, try and tell them to turn on tc
    mc = kwargs.get('multiround_primary_clustering', False)
    tc = kwargs.get('run_tertiary_clustering', False)
    if mc and not tc:
        logging.info(f"Hey! You're running multiround_primary_clustering but not run_tertiary_clustering! You should add --run_tertiary_clustering when running with multiround_primary_clustering to avoid weird placement; see https://drep.readthedocs.io/en/latest/choosing_parameters.html#using-greedy-algorithms for more info")


GENOMEINFO_REQUIRED_COLUMNS = ['genome', 'completeness', 'contamination']
GENOMEINFO_DELIMITERS = [(',', 'comma'), ('\t', 'tab'), (';', 'semicolon'), ('|', 'pipe')]

# Columns that dRep knows what to do with in a genomeInfo table
GENOMEINFO_KNOWN_COLUMNS = ['genome', 'completeness', 'contamination',
                            'strain_heterogeneity', 'length', 'N50',
                            'location', 'centrality']

# Raw CheckM2 (quality_report.tsv) and CheckM1 (--tab_table) column names
GENOMEINFO_COLUMN_TRANSLATION = {
    'Name': 'genome',                                # CheckM2
    'Bin Id': 'genome',                              # CheckM1
    'Completeness': 'completeness',                  # both
    'Contamination': 'contamination',                # both
    'Strain heterogeneity': 'strain_heterogeneity',  # CheckM1
}

# CheckM2 run with --general / --specific / --allmodels reports these instead
# of a plain "Completeness" column; the first one present is used
GENOMEINFO_COMPLETENESS_FALLBACKS = ['Completeness_General', 'Completeness_Specific']

def _genomeInfo_translation(columns):
    '''
    Figure out how to rename raw CheckM1 / CheckM2 columns into genomeInfo columns

    Raw CheckM2 output is a perfectly good genomeInfo file except that its
    columns are named "Name", "Completeness", and "Contamination", so translate
    it rather than making the user do it by hand (issue #305). Columns that are
    already there under the dRep name are never overwritten

    Args:
        columns: the columns of the table that was loaded

    Returns:
        dict: {current column name: dRep column name}
    '''
    columns = list(columns)
    translation = {c: n for c, n in GENOMEINFO_COLUMN_TRANSLATION.items()
                   if (c in columns) and (n not in columns)}

    if ('completeness' not in columns) and ('Completeness' not in columns):
        for c in GENOMEINFO_COMPLETENESS_FALLBACKS:
            if c in columns:
                translation[c] = 'completeness'
                break

    # Never rename two columns into the same one; first in the file wins
    deduped = {}
    for c in columns:
        n = translation.get(c, None)
        if (n is not None) and (n not in deduped.values()):
            deduped[c] = n

    return deduped

def load_genomeInfo(location):
    '''
    Load a user-provided genomeInfo file, figuring out the format as you go

    pandas happily parses a .tsv with sep=',' (you just get one mangled column),
    so the delimiter can't be picked based on which read_csv call fails to raise
    an exception. Instead try each delimiter and keep the one that actually
    yields the columns dRep needs (issue #305). Raw CheckM1 / CheckM2 output is
    then translated into genomeInfo columns

    Args:
        location: location of the genomeInfo file

    Returns:
        DataFrame: genomeInfo
    '''
    best = None
    for sep, sep_name in GENOMEINFO_DELIMITERS:
        try:
            db = pd.read_csv(location, sep=sep)
        except Exception:
            continue
        translation = _genomeInfo_translation(db.columns)
        columns = [translation.get(c, c) for c in db.columns]
        found = len([c for c in GENOMEINFO_REQUIRED_COLUMNS if c in columns])
        score = (found, len(db.columns))
        if (best is None) or (score > best[0]):
            best = (score, sep_name, db, translation)

    if best is None:
        raise Exception("Cannot parse the genomeInfo file {0}; it must be a "
                        "comma- or tab-delimited table".format(location))

    (found, _), sep_name, Idb, translation = best
    logging.debug("Parsed genomeInfo file {0} as {1}-delimited; the columns are "
                  "{2}".format(location, sep_name, list(Idb.columns)))

    # Translate raw CheckM1 / CheckM2 output
    if len(translation) > 0:
        logging.info("Translating the columns of the provided genomeInfo: {0}".format(
            ', '.join(['{0} -> {1}'.format(c, n) for c, n in translation.items()])))
        for c in GENOMEINFO_COMPLETENESS_FALLBACKS:
            if translation.get(c, None) == 'completeness':
                logging.warning('This CheckM2 output has no "Completeness" column, '
                                'so "{0}" is being used as completeness'.format(c))
        Idb = Idb.rename(columns=translation)
        Idb = Idb[[c for c in GENOMEINFO_KNOWN_COLUMNS if c in Idb.columns]]

    if found < len(GENOMEINFO_REQUIRED_COLUMNS):
        logging.warning("Could not find the columns {0} in the genomeInfo file "
                        "{1}; the best guess of its format is {2}-delimited "
                        "with the columns {3}".format(
                            GENOMEINFO_REQUIRED_COLUMNS, location, sep_name,
                            list(Idb.columns)))

    return Idb

def _get_run_genomeInfo(workDirectory, bdb, **kwargs):
    '''
    Through kwargs and the wd, get genomeInfo

    Args:
        wd: workDirectory
        bdb: current bdb
        kwrags: keyword arguments

    Keyword arguments:
        no_run: if True, don't run any programs and return None if genomeInfo can't be made

    Returns:
        DataFrame: genomeInfo
    '''

    if kwargs.get('genomeInfo', None) != None:
        logging.debug("Loading provided genome quality information")
        Idb = load_genomeInfo(kwargs.get('genomeInfo'))
        try:
            Tdb = _validate_genomeInfo(Idb, bdb)
        except IndexError:
            bdb_cleanup = bdb.loc[~(bdb['genome'].isin(Idb['genome']))]
            missing_count = bdb_cleanup.shape[0]
            logging.debug("Missing info on {0} genomes,"
                          " running CheckM".format(missing_count))
            Chdb_cleanup = _run_checkM_wrapper(bdb_cleanup,
                                               workDirectory,
                                               **kwargs)
            Idb_cleanup = chdb_to_genomeInfo(Chdb_cleanup)
            Idb_combined = pd.concat([Idb, Idb_cleanup])
            Tdb = _validate_genomeInfo(Idb_combined, bdb)
        Gdb = _add_lengthN50(Tdb, bdb)

    elif workDirectory.hasDb('genomeInfo'):
        logging.debug("Loading genomeInfo.csv from work directory")
        Idb = workDirectory.get_db('genomeInfo')
        Tdb = _validate_genomeInfo(Idb, bdb)
        Gdb = _add_lengthN50(Tdb, bdb)

    elif workDirectory.hasDb('Chdb'):
        logging.debug("Loading Chdb.csv from work directory")
        Chdb = workDirectory.get_db('Chdb')
        Idb = chdb_to_genomeInfo(Chdb)
        Tdb = _validate_genomeInfo(Idb, bdb)
        Gdb = _add_lengthN50(Tdb, bdb)

    elif kwargs.get('no_run', False):
        logging.debug("Making basic genomeInfo")
        Gdb = calc_genome_info(bdb['location'].tolist())
        del Gdb['location']

    else:
        logging.debug("Running CheckM")
        Chdb = _run_checkM_wrapper(bdb, workDirectory, **kwargs)
        Idb = chdb_to_genomeInfo(Chdb)
        Tdb = _validate_genomeInfo(Idb, bdb)
        Gdb = _add_lengthN50(Tdb, bdb)

    return Gdb

def _validate_genomeInfo(Idb, bdb):
    '''
    Validate genomeinfo file; merge in Gdb if needed

    Args:
        genomeInfo: DataFrame of genome info
        bdb: DataFrame with genomes to confirm

    Returns:
        DataFrame: Validated genomeInfo
    '''
    try:
        logging.debug("HERE IS GENOME INFO:")
        logging.debug('\n' + str(Idb.head()))
        logging.debug("There are the columns: {0}".format(list(Idb.columns)))
    except:
        logging.warning(Idb)

    # Make sure it has required columns
    for r in ['completeness', 'contamination', 'genome']:
        if r not in Idb.columns:
            raise KeyError("{0} missing from GenomeInfo; the columns that are "
                           "there are {1}".format(r, list(Idb.columns)))

    # Make sure correct datatypes
    for r in ['completeness', 'contamination', 'strain_heterogeneity']:
        if r in Idb:
            Idb[r] = Idb[r].astype(float)

    # See if full path was used
    for genome in list(bdb['genome'].unique()):
        if genome not in Idb['genome'].tolist():
            if os.path.basename(genome) in [os.path.basename(x) for x in Idb['genome']]:
                logging.warning("Provided genome info has full genome path- correcting")
                Idb['location'] = Idb['genome']
                Idb['genome'] = [os.path.basename(x) for x in Idb['location']]
                break

    # See if the file extension was stripped (this is what CheckM2 does)
    have = set(Idb['genome'].astype(str))
    missing = [g for g in bdb['genome'].unique() if g not in have]
    if len(missing) > 0:
        matches = {}
        for genome in missing:
            base = os.path.splitext(genome)[0]
            if base in have:
                matches.setdefault(base, []).append(genome)

        # Only correct names that map back to a single genome
        ambiguous = {b: g for b, g in matches.items() if len(g) > 1}
        if len(ambiguous) > 0:
            logging.warning("Provided genome info is missing the file extension on "
                            "genomes that differ only by extension, so it can't be "
                            "corrected: {0}".format(sorted(ambiguous.keys())))
        translation = {b: g[0] for b, g in matches.items() if len(g) == 1}
        if len(translation) > 0:
            logging.warning("Provided genome info is missing the file extension on "
                            "{0} genomes- correcting".format(len(translation)))
            Idb['genome'] = [translation.get(g, g) for g in Idb['genome'].astype(str)]

    # Make sure it matchs up with bdb
    for genome in list(bdb['genome'].unique()):
        if genome not in Idb['genome'].tolist():
            raise IndexError("{0} missing from GenomeInfo".format(genome))

    # Throw warnings if you think this is weird
    for r in ['completeness', 'contamination', 'strain_heterogeneity']:
        if r in Idb:
            if (Idb[r].max() <= 1) & (Idb[r].min() > 0):
                logging.warning("GenomeInfo has no values over 1 for {0}".format(r) + \
                    "- these should be 0-100, not 0-1!")

    return Idb

def _add_lengthN50(Idb, bdb):
    '''
    If Gdb doesn't have length or N50, add it
    '''
    # Figure out if you need to add them
    add = False
    for r in ['length', 'N50']:
        if r not in Idb:
            add = True

    if not add:
        return Idb

    Gdb = calc_genome_info(bdb['location'].tolist())
    for r in ['length', 'N50']:
        if r not in Idb:
            Idb[r] = Idb['genome'].map(Gdb.set_index('genome')[r].to_dict())

    return Idb

def calc_genome_info(genomes: list):
    '''
    Calculate the length and N50 of a list of genome locations

    Args:
        genomes: list of locations of genomes

    Returns:
        DataFrame: pandas dataframe with ["location", "length", "N50", "genome"]
    '''
    table = {}
    for att in ['location', 'length', 'N50', 'genome']:
        table[att] = []

    for loc in genomes:
        table['location'].append(loc)
        table['genome'].append(os.path.basename(loc))
        table['length'].append(calc_fasta_length(loc))
        table['N50'].append(calc_n50(loc))

    return pd.DataFrame(table)


def filter_bdb(bdb, Gdb, **kwargs):
    '''
    Filter bdb based on Gdb

    Args:
        bdb: DataFrame with ["genome"]
        Gdb: DataFrame with ["genome", "completeness", "contamination"]

    Keyword args:
        min_comp: Minimum genome completeness (%)
        max_con: Maximum genome contamination (%)

    Returns:
        DataFrame: bdb filtered based on completeness and contamination
    '''
    # Get kwargs set up
    min_comp = kwargs.get('completeness',False)
    max_con = kwargs.get('contamination',False)

    # log the number of staring genomes
    start_genomes = list(bdb['genome'].unique())
    if len(start_genomes) <= 0:
        raise ValueError('No genomes')

    # Filter Gdb based on the required metrics
    db = Gdb.copy()
    if (min_comp is not False) and (min_comp is not None):
        db = db[(db['completeness'] >= min_comp)]
    if (max_con is not False) and (max_con is not None):
        db = db[db['contamination'] <= max_con]

    # Make a list of the remaining genomes
    keep_genomes = list(db['genome'].unique())

    # filter bdb according to these genomes
    bdb = bdb[bdb['genome'].isin(keep_genomes)]

    logging.info("{0:.2f}% of genomes passed checkM filtering".format(\
            (len(keep_genomes)/len(start_genomes))*100))
    return bdb

def _filter_bdb_length(bdb, Gdb, min_length):
    '''
    Filter bdb (['genome', 'location']) based on the minimum length in Gdb
    (['location', 'length', 'N50'])

    Args:
        bdb: DataFrame
        Gdb: DataFrame
        min_length: length to filter on

    Returns:
        DataFrame: bdb filtered by length
    '''

    start = len(bdb['location'].unique())
    bdb['length'] =  bdb['location'].map(Gdb.set_index('location')['length'].to_dict())
    x = bdb[bdb['length'] >= min_length]
    end = len(x['location'].unique())

    logging.info("{0:.2f}% of genomes passed length filtering".format((end/start)*100))

    return x

def validate_chdb(Chdb, bdb):
    '''
    Make sure all genomes in bdb are in Chdb

    Args:
        Chdb: dataframe of checkM information
        bdb: dataframe with ['genome']
    '''
    quit = False
    b_genomes = bdb['genome'].tolist()
    for genome in b_genomes:
        if genome not in Chdb['Bin Id'].tolist():
            logging.error("{0} is not in checkM db".format(genome))
            quit = True
    if quit:
        logging.error("New checkM db needs to be made\nSee https://drep.readthedocs.io/en/latest/advanced_use.html#troubleshooting-checkm for help troubleshooting")
        sys.exit()
    return

def _validate_arguments(wd,**kwargs):
    '''
    Validate arguments to the filter wrapper

    1) Make sure you either have a genome list or Bdb to filter. Bdb is the rarer
    case, but can be done. Throw warnings if needed.

    Args:
        wd (WorkDirectory): The current workDirectory
        **kwargs: Command line arguments

    Returns:
        Nothing
    '''

    # Figure out what you're going to filter
    if wd.hasDb('Wdb'):
        logging.warning("NOTE: Wdb already exists! This will not be filtered! Be sure you know what you're doing")
    if wd.hasDb('Bdb'):
        if kwargs.get('genomes',None) != None:
            logging.error("Both Bdb and a genome list are found- either don't include "\
                    + "a genome list or start a new work directory!")
            sys.exit()
        if wd.hasDb('Cdb'):
            logging.warning("NOTE: Clustering already exists! This will not be filtered! Be sure you know what you're doing")
    else:
        if kwargs.get('genomes',None) == None:
            logging.error("I don't have anything to filter! Give me a genome list")
            sys.exit()

    return

def _run_checkM_wrapper(bdb, workDirectory, **kwargs):
    '''
    Controller for running checkM through a workDirectory
    '''
    # Run prodigal
    prod_folder = workDirectory.get_dir('prodigal')
    logging.info("Running prodigal")
    run_prodigal(bdb['location'].tolist(), prod_folder, wd=workDirectory, **kwargs)

    # Make the folder to house the checkM info
    checkM_loc = workDirectory.get_dir('checkM')

    # Run checkM
    logging.info("Running checkM")
    checkM_outfolder = checkM_loc + 'checkM_outdir/'
    Chdb = run_checkM(prod_folder, checkM_outfolder, wd=workDirectory, **kwargs)
    validate_chdb(Chdb, bdb)

    # Fix genome size and N50 of Chdb
    Chdb = _fix_chdb(Chdb,bdb)

    # Save checkM run
    workDirectory.store_db(Chdb,'Chdb')

    return Chdb

def _fix_chdb(Chdb, Bdb):
    '''
    Add corrent genome length and N50 info when running checkM with proteins
    '''
    g2s = {}
    g2n = {}
    for genome in Chdb['Bin Id'].unique():
        loc = Bdb['location'][Bdb['genome'] == genome].tolist()[0]
        g2s[genome] = calc_fasta_length(loc)
        g2n[genome] = calc_n50(loc)
    Chdb['Genome size (bp)'] = Chdb['Bin Id'].map(g2s)
    Chdb['N50 (scaffolds)'] = Chdb['Bin Id'].map(g2n)

    return Chdb

def calc_n50(loc):
    '''
    Calculate the N50 of a .fasta file

    Args:
        loc: location of .fasta file.

    Returns:
        int: N50 of .fasta file.
    '''
    lengths = []
    is_header = True

    if loc.endswith('.gz'):
        open_func = gzip.open
        mode = 'rt'
    else:
        open_func = open
        mode = 'r'

    with open_func(loc, mode) as handle:
        seq_length = 0
        for line in _skip_leading_comments(handle):
            if line.startswith('>'):
                if not is_header:
                    lengths.append(seq_length)
                    seq_length = 0
                is_header = True
            else:
                seq_length += len(line.strip())
                is_header = False
        if not is_header:
            lengths.append(seq_length)

    half = sum(lengths) / 2
    tally = 0
    for l in sorted(lengths, reverse=True):
        tally += l
        if tally > half:
            return l


def run_prodigal(genome_list, out_dir, **kwargs):
    '''
    Run prodigal on a set of genomes, store the output in the out_dir

    Args:
        genome_list: list of genomes to run prodigal on
        out_dir: output directory to store prodigal output

    Keyword Args:
        processors: number of processors to multithread with
        exe_loc: location of prodigal excutible (will try and find with shutil if not provided)
        debug: log all of the commands
        wd: if you want to log commands, you also need the wd

    '''
    # Get set up
    t = kwargs.get('processors','6')
    loc = kwargs.get('exe_loc', None)
    if loc == None:
        loc = drep.get_exe('prodigal')

    # Make sure it's a list
    assert type(genome_list) == list

    # Make list of commands
    cmds = []
    for genome in genome_list:
        fna = "{0}{1}".format(os.path.join(out_dir,os.path.basename(genome)),'.fna')
        faa = "{0}{1}".format(os.path.join(out_dir,os.path.basename(genome)),'.faa')
        if os.path.exists(fna) and os.path.exists(faa):
            pass
        else:
            cmds.append(['prodigal','-i',genome,'-d',fna,'-a',faa,'-m','-p','single'])

    # Run commands
    if len(cmds) > 0:
        if ('wd' in kwargs) and (kwargs.get('debug', False) == True):
            logdir = kwargs.get('wd').get_dir('cmd_logs')
        else:
            logdir = False
            #logdir = "/home/mattolm/Programs/drep/tests/test_backend/logs/"

        drep.thread_cmds(cmds, shell=False, logdir=logdir, t=int(t))

    else:
        logging.info("Past prodigal runs found- will not re-run")

def run_checkM(genome_folder_whole, checkm_outf_whole, **kwargs):
    '''
    Run checkM

    WARNING- this will result in wrong genome length and genome N50 estimate, due to
    it being run on prodigal output

    Args:
        genome_folder: location of folder to run checkM on - should be full of files ending in .faa (result of prodigal)
        checkm_outf: location of folder to store checkM output

    Keyword args:
        processors: number of threads
        checkm_method: either lineage_wf or taxonomy_wf
        debug: log all of the commands
        wd: if you want to log commands, you also need the wd
        set_recursion: if not 0, set the python recursion
    '''
    # Get set up
    check_exe = _checkm_get_exe()
    t = str(kwargs.get('processors','6'))
    checkm_method = kwargs.get('checkM_method', 'lineage_wf')
    checkm_group_size = kwargs.get('checkm_group_size', 1000)

    # Set recursion
    R = kwargs.get('set_recursion', '0')
    if R != '0':
        logging.warning('Setting Maximum Recursion depth to {0}'.format(R))
        sys.setrecursionlimit(int(R))

    # Establish groups
    dbs = []
    for genome_folder, checkm_outf in _iterate_checkm_groups(genome_folder_whole, checkm_outf_whole, checkm_group_size):

        # Run checkM initial. Its own results table isn't used (the `qa` run
        # below makes the one dRep reads), so don't ask for it: CheckM 1.4
        # removed -f and --tab_table from the workflow commands.
        if checkm_method == 'taxonomy_wf':
             cmd = [check_exe,checkm_method,'domain','Bacteria',genome_folder,checkm_outf,
                '-t',str(t),'-g','-x','faa']
        else:
             cmd = [check_exe,checkm_method,genome_folder,checkm_outf,
                '-t',str(t),'-g','-x','faa']
             # CheckM 1.4 also removed --pplacer_threads (it no longer uses pplacer)
             if _checkm_has_option(check_exe, checkm_method, '--pplacer_threads'):
                 cmd += ['--pplacer_threads', str(min(64, int(t)))]

        logging.debug("Running CheckM with command: {0}".format(' '.join(cmd)))

        if ('wd' in kwargs) & (kwargs.get('debug', False) == True):
            logdir = kwargs.get('wd').get_dir('cmd_logs')
        else:
            logdir = False
        drep.run_cmd(cmd, shell=False, logdir=logdir)

        # Run checkM again for the better table
        if checkm_method == 'taxonomy_wf':
            lineage = checkm_outf + 'Bacteria.ms'
        else:
            lineage = checkm_outf + 'lineage.ms'
        desired_file = checkm_outf + 'Chdb.tsv'
        cmd = [check_exe,'qa', lineage, checkm_outf, '-f', desired_file, '-t',\
                str(t), '--tab_table','-o', '2']
        logging.debug("Running CheckM with command: {0}".format(' '.join(cmd)))

        if ('wd' in kwargs) & (kwargs.get('debug', False) == True):
            logdir = kwargs.get('wd').get_dir('cmd_logs')
        else:
            logdir = False
        drep.run_cmd(cmd, shell=False, logdir=logdir)

        # Load table
        try:
            chdb = pd.read_table(desired_file,sep='\t')
            chdb['Bin Id'] = chdb['Bin Id'].astype(str)
        except:
            logging.error("!!! checkM failed !!!\nSee https://drep.readthedocs.io/en/latest/advanced_use.html#troubleshooting-checkm for help troubleshooting")
            sys.exit()

        # Return table
        dbs.append(chdb)

    return pd.concat(dbs).reset_index(drop=True)

def _checkm_has_option(check_exe, command, option):
    '''
    Whether `checkm <command> -h` lists `option`. CheckM's options differ
    between versions (1.4 dropped several), so check instead of assuming.
    '''
    key = (check_exe, command)
    if key not in _CHECKM_HELP:
        try:
            out = subprocess.run([check_exe, command, '-h'], capture_output=True,
                                 text=True, timeout=120)
            _CHECKM_HELP[key] = out.stdout + out.stderr
        except Exception:
            _CHECKM_HELP[key] = ''
    return option in _CHECKM_HELP[key]


_CHECKM_HELP = {}


def _checkm_get_exe():
    loc, works = drep.d_bonus.find_program('checkm')
    if loc == None:
        logging.error('Cannot locate the program {0}- make sure its in the system path' \
                      .format('checkm'))
        sys.exit()
    if works == False:
        logging.error('Program {0} is not working!! Im going to crash now' \
                      .format('checkm'))
        sys.exit()
    return loc

def _iterate_checkm_groups(genome_folder_whole, checkm_outf_whole, checkm_group_size):
    """
    Break up the checkM input into groups of checkm_group_size
    """
    # Get the number of prodigal files you have
    total_genes = glob.glob(os.path.join(genome_folder_whole, '*faa'))
    chunks = [total_genes[x:x + checkm_group_size] for x in range(0, len(total_genes), checkm_group_size)]

    if len(chunks) == 1:
        yield genome_folder_whole, checkm_outf_whole

    else:
        logging.info(f"Running checkM in {len(chunks)} chunks")

        if not os.path.isdir(checkm_outf_whole):
            os.mkdir(checkm_outf_whole)

        for i, chunk in enumerate(chunks):
            logging.info(f"Running checkM chunk {i}")

            new_checkm_out = os.path.join(checkm_outf_whole, f"genome_chunk_{i}_out/")
            new_checkm_prods = os.path.join(checkm_outf_whole, f"genome_chunk_{i}_genes")

            os.mkdir(new_checkm_out)
            os.mkdir(new_checkm_prods)

            for faa in chunk:
                os.symlink(faa, os.path.join(new_checkm_prods, os.path.basename(faa)))

            yield new_checkm_prods, new_checkm_out

def calc_fasta_length(fasta_loc):
    '''
    Calculate the length of the .fasta file and return length

    Args:
        fasta_loc: location of .fasta file

    Returns:
        int: total length of all sequences in the .fasta file
    '''
    total = 0

    if fasta_loc.endswith('.gz'):
        open_func = gzip.open
        mode = 'rt'
    else:
        open_func = open
        mode = 'r'

    with open_func(fasta_loc, mode) as handle:
        for line in _skip_leading_comments(handle):
            if line.startswith('>'):
                pass
            else:
                total += len(line.strip())

    return total


def _skip_leading_comments(handle):
    '''
    Yield the lines of a FASTA file, leaving out ';' comment lines and blank
    lines before the first record (the original Pearson FASTA comment form,
    also used for FAIR-bioHeaders metadata). Without this they are counted as
    sequence. Lines after the first record are passed through unchanged.
    '''
    lines = iter(handle)
    for line in lines:
        if line.startswith(';') or not line.strip():
            continue
        yield line
        break
    yield from lines


def chdb_to_genomeInfo(chdb):
    '''
    Convert the output of checkM (chdb) into genomeInfo

    Args:
        chdb: dataframe of checkM

    Returns:
        DataFrame: genomeInfo
    '''
    Gdb = chdb.copy()
    Gdb.rename(columns={'Bin Id': 'genome', 'Completeness': 'completeness',\
        'Contamination':'contamination', \
        'Strain heterogeneity':'strain_heterogeneity'}, inplace=True)
    Gdb = Gdb[['genome', 'completeness', 'contamination', 'strain_heterogeneity']]
    return Gdb
