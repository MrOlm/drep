import glob
import logging
import os
import re
import shutil
import subprocess
import sys

import numpy as np
import pandas as pd

import drep
import drep.d_cluster.utils
# from drep.d_cluster.utils import _get_genome_name_from_fasta, process_deltafiles, _randomString, gen_gANI_cmd, \
#     process_gani_files, gen_goANI_cmd, process_goani_files

def run_pairwise_ANImf(genome_list, ANIn_folder, **kwargs):
    '''
    Given a list of genomes and an output folder, compare all genomes using ANImf

    Args:
        genome_list: list of locations of genome files
        ANIn_folder: folder to store the output of comparison

    Keyword arguments:
        processors: threads to use
        debug: if true save extra output
        wd: needed if debug is True
    '''
    p = kwargs.get('processors',6)
    genomes = genome_list

    # Make folder if doesnt exist
    if not os.path.exists(ANIn_folder):
        os.makedirs(ANIn_folder)

    # MUMmer 3's nucmer is a Perl script that passes file names through a
    # shell, so a genome named like `bin_$(cmd).fna` would run `cmd` even
    # though dRep itself never uses a shell. Give MUMmer only neutral names:
    # hard links (or copies) of the genomes, and a neutral output prefix. Only the final
    # .delta.filtered file (written by Python, via the '>' redirect) carries
    # the genome names that the results are parsed from.
    safe_folder = os.path.join(ANIn_folder, 'nucmer_safe_names')
    safe = _neutral_genome_links(genomes, safe_folder)

    # Gen commands
    cmds = []
    files = []
    for i, g1 in enumerate(genomes):
        # Make it so each reference is it's own folder, to spread out .delta files
        cur_folder = os.path.join(ANIn_folder, drep.d_cluster.utils._get_genome_name_from_fasta(g1))
        if not os.path.exists(cur_folder):
            os.makedirs(cur_folder)

        for j, g2 in enumerate(genomes):
            file_name = "{0}/{1}_vs_{2}".format(cur_folder,
                        drep.d_cluster.utils._get_genome_name_from_fasta(g1),
                        drep.d_cluster.utils._get_genome_name_from_fasta(g2))
            files.append(file_name)

            # If the file doesn't already exist, add it to what needs to be run
            if not os.path.isfile(file_name + '.delta.filtered'):
                cmds.append(gen_animf_cmd(file_name, safe[g1], safe[g2],
                    nucmer_prefix=os.path.join(safe_folder, 'pair_{0}_{1}'.format(i, j))))

    # Run commands
    if len(cmds) > 0:
        for c in cmds:
            logging.debug('; '.join(' '.join(x) for x in c))

        if ('wd' in kwargs) and (kwargs.get('debug', False)):
            logdir = kwargs.get('wd').get_dir('cmd_logs')
        else:
            logdir = False
        # Each entry is [nucmer, delta-filter], run in order without a shell
        drep.thread_cmds(cmds, logdir=logdir, t=int(p))

    # Make dictionary of genome lengths
    org_lengths = {}
    for genome in genomes:
        org_lengths[drep.d_cluster.utils._get_genome_name_from_fasta(genome)] = drep.d_filter.calc_fasta_length(genome)

    # Parse output
    deltafiles = ["{0}.delta.filtered".format(f) for f in files]
    df = drep.d_cluster.utils.process_deltafiles(deltafiles, org_lengths, **kwargs)

    return df


def run_pairwise_fastANI(genome_list, outdir, **kwargs):
    p = kwargs.get('processors',6)
    code = drep.d_cluster.utils._randomString(stringLength=10)

    # Make folders
    if not os.path.exists(outdir):
        os.makedirs(outdir)
    tmp_dir = os.path.join(outdir, 'tmp/')
    if not os.path.exists(tmp_dir):
        os.makedirs(tmp_dir)

    # Make genome list
    glist = os.path.join(tmp_dir, 'genomeList')
    glist = _make_glist(genome_list, glist)

    # Gen command
    exe_loc = drep.get_exe('fastANI')
    out_base = os.path.join(outdir, 'fastANI_out_{0}'.format(code))
    cmd = [exe_loc, '--ql', glist, '--rl', glist, '-o', out_base, '--matrix', '-t', str(p), "--minFraction", str(0)]
    logging.debug(' '.join(cmd) + ' ' + code)

    # Run command
    if ('wd' in kwargs) and (kwargs.get('debug', False)):
        logdir = kwargs.get('wd').get_dir('cmd_logs')
    else:
        logdir = False
    drep.thread_cmds([cmd], shell=False, logdir=logdir, t=1)

    # Load results
    fdb = load_fastani(out_base)

    # fix missing ones
    try:
        fdb = _fix_fastani(fdb)
        return fdb

    # handle broken self
    except:
        logging.error("CRITICAL ERROR WITH SECONDARY CLUSTERING CODE {0}; SKIPPING".format(code))
        return pd.DataFrame()

def run_pairwise_skani(genome_list, outdir, **kwargs):
    p = kwargs.get('processors',6)
    code = drep.d_cluster.utils._randomString(stringLength=10)
    extra_cmd = kwargs.get('skani_extra', "")

    # Make folders
    if not os.path.exists(outdir):
        os.makedirs(outdir)
    tmp_dir = os.path.join(outdir, 'tmp/')
    if not os.path.exists(tmp_dir):
        os.makedirs(tmp_dir)

    # Make genome list
    glist = os.path.join(tmp_dir, 'genomeList')
    glist = _make_glist(genome_list, glist)

    # Gen command
    exe_loc = drep.get_exe('skani')
    out_base = os.path.join(outdir, 'skani_out_{0}'.format(code))
    #cmd = [exe_loc, '--ql', glist, '--rl', glist, '-o', out_base, '--matrix', '-t', str(p), "--minFraction", str(0)]
    cmd = [exe_loc, "triangle", "-t", str(p), '-o', out_base, '--full-matrix', '-l', glist, '--detailed', '-s', "1", '--min-af', "0"]
    if extra_cmd != "":
        cmd += extra_cmd.split(' ')

    logging.debug(' '.join(cmd) + ' ' + code)

    # Run command
    if ('wd' in kwargs) and (kwargs.get('debug', False)):
        logdir = kwargs.get('wd').get_dir('cmd_logs')
    else:
        logdir = False
    drep.thread_cmds([cmd], shell=False, logdir=logdir, t=1)

    # skani writes nothing if it couldn't read any genome in this group;
    # return no rows so the missing genomes are reported, not a FileNotFoundError
    if not os.path.isfile(out_base):
        return pd.DataFrame()

    # Load results
    fdb = load_skani(out_base)

    return fdb

def load_triangle_matrix(file_path):
    with open(file_path, 'r') as f:
        lines = f.readlines()

    # Get the number of genomes
    num_genomes = int(lines[0].strip())

    # Initialize lists to store data
    reference = []
    query = []
    ani = []

    # Parse the matrix
    for i in range(1, num_genomes + 1):
        row = lines[i].strip().split('\t')
        ref_genome = row[0]
        for j in range(1, i + 1):
            query_genome = lines[j].strip().split('\t')[0]
            ani_value = float(row[j])
            reference.append(ref_genome)
            query.append(query_genome)
            ani.append(ani_value)

    # Create a DataFrame
    df = pd.DataFrame({'reference': reference, 'querry': query, 'ani': ani})
    return df

def load_matrix_to_dataframe(file_path):
    with open(file_path, 'r') as file:
        lines = file.readlines()

    num_genomes = int(lines[0].strip())
    genomes = [line.split('\t')[0] for line in lines[1:num_genomes + 1]]

    data = []
    for i in range(num_genomes):
        for j in range(num_genomes):
            genome1 = genomes[i]
            genome2 = genomes[j]
            ani = float(lines[i + 1].split('\t')[j + 1])
            data.append([genome1, genome2, ani])

    df = pd.DataFrame(data, columns=['reference', 'querry', 'ani'])
    return df

def fastani_one_vs_many(one, many, genome_rep_file, outdir, **kwargs):
    p = kwargs.get('processors', 6)
    code = drep.d_cluster.utils._randomString(stringLength=10)
    tmp_dir = kwargs.get('tmp_dir')
    logdir = kwargs.get('logdir')
    exe_loc = kwargs.get('current_exe')
    redo = kwargs.get('redo', False)

    # Gen command
    out_base = os.path.join(outdir, 'fastANI_out_{0}'.format(code))
    cmd = [exe_loc, '-q', one, '--rl', genome_rep_file, '-o', out_base, '--matrix', '-t', str(p), "--minFraction", str(0)]
    logging.debug(' '.join(cmd) + ' ' + code)

    # Run command
    drep.thread_cmds([cmd], shell=False, logdir=logdir, t=1)

    # Load results
    fdb = load_fastani(out_base)

    return fdb

def load_fastani(file):
    fdb = pd.read_csv(file, names=['reference', 'querry', 'ANI', 'j1', 'j2'], sep=r'\s+')
    for c in ['reference', 'querry']:
        fdb[c] = [drep.d_cluster.utils._get_genome_name_from_fasta(x) for x in fdb[c]]
    fdb = fdb.rename(columns={'ANI':'ani'})
    fdb['alignment_coverage'] = [(j1/j2) for j1, j2 in zip(fdb['j1'], fdb['j2'])]
    fdb = fdb[['reference', 'querry', 'ani', 'alignment_coverage']]
    fdb['ani'] = [x/100 for x in fdb['ani']]

    return fdb

def load_skani(file):
    # Load the ani triangle
    adb = load_triangle_matrix(file)
    adb['ani'] = adb['ani'] / 100

    # Make symnetrical
    db = adb.rename(columns={'reference':'querry', 'querry':'reference'})
    db = db[db['reference'] != db['querry']]
    adb = pd.concat([adb, db], ignore_index=True).reset_index(drop=True)

    # Load the af triangle. skani reports aligned fractions as percentages
    # (0-100); every other dRep algorithm reports alignment_coverage on a 0-1
    # scale, and that is what cov_thresh is compared against in
    # make_linkage_Ndb. Without this conversion the coverage filter is inert for
    # skani (e.g. a pair aligning over only 1% of the genome has
    # alignment_coverage=1.04, which sails past a cov_thresh of 0.5), which can
    # merge distantly related genomes that share a small conserved region.
    tdb = load_matrix_to_dataframe(file + '.af').rename(columns={'ani':'alignment_coverage'})
    tdb['alignment_coverage'] = tdb['alignment_coverage'] / 100

    # Merge
    assert len(adb) == len(tdb)
    fdb = pd.merge(adb, tdb, how='inner')

    # parse
    for c in ['reference', 'querry']:
        fdb[c] = [drep.d_cluster.utils._get_genome_name_from_fasta(x) for x in fdb[c]]

    return fdb

def _fix_fastani(odb):
    # Add back missing genomes
    fdb = odb.pivot(index="reference", columns="querry", values="ani")
    fdb.reset_index(level=0, inplace=True)
    fdb.fillna(0, inplace=True)
    fdb = fdb.melt(id_vars=['reference']).rename(
            columns={'value':'ani'})

    # Add back alignment coverage
    fdb = pd.merge(fdb, odb[['reference', 'querry', 'alignment_coverage']], on=['reference', 'querry'], how='outer')
    fdb['alignment_coverage'] = fdb['alignment_coverage'].fillna(0)

    assert len(fdb['reference'].unique()) == len(fdb['querry'].unique())
    assert len(fdb) == (len(fdb['reference'].unique()) * len(fdb['querry'].unique()))

    return fdb


def run_skani_triangle_sparse(genome_list, outdir, screen, min_af=15, **kwargs):
    """
    Run `skani triangle --sparse` and return the path to the sparse output file.

    The sparse output is an edge list of only the above-screening-threshold pairs,
    so it never materializes the N^2 matrix on disk or in memory. It is meant to
    be streamed (see union_find.cluster_skani_sparse_files), not loaded whole.

    Args:
        genome_list: list of genome file locations.
        outdir: directory to write the sparse output and temp files.
        screen: skani -s screening threshold (percent identity). Pairs below this
            are discarded during sketching and never appear in the output. Should
            be <= the primary ANI threshold so no real edges are missed.
        min_af: skani --min-af, the minimum percent of a genome that must align
            for the pair to be reported. See the note below -- do not set this to
            0 for primary clustering.

    Keyword Args:
        processors: threads for skani (default 6).
        skani_extra: extra args passed through to skani triangle.
        wd, debug: for command logging.

    Returns:
        Path to the sparse skani output file.
    """
    p = kwargs.get('processors', 6)
    code = drep.d_cluster.utils._randomString(stringLength=10)
    extra_cmd = kwargs.get('skani_extra', "")

    if not os.path.exists(outdir):
        os.makedirs(outdir)
    tmp_dir = os.path.join(outdir, 'tmp/')
    if not os.path.exists(tmp_dir):
        os.makedirs(tmp_dir)

    glist = os.path.join(tmp_dir, 'genomeList_{0}'.format(code))
    glist = _make_glist(genome_list, glist)

    exe_loc = drep.get_exe('skani')
    check_skani_version(exe_loc)
    out_file = os.path.join(outdir, 'skani_sparse_{0}.tsv'.format(code))
    # min_af matters far more than it looks, because MASH similarity and skani ANI
    # measure different things. MASH compares k-mers across the whole genome, so
    # two genomes sharing only a small conserved region score as distant. skani's
    # ANI is the identity *within aligned regions only*, so that same pair reports
    # a high ANI and (with min_af 0) becomes a primary-clustering edge. Under
    # single linkage those few spurious bridges chain everything together: on 10k
    # UHGG genomes, --min-af 0 collapsed 59% of the dataset into one primary
    # cluster (largest 5857) while skani's 15% default reproduced the MASH
    # partition almost exactly (984 clusters vs MASH's 989, largest 626 vs 626).
    # The aligned-fraction filter is what makes skani's ANI comparable to MASH's
    # whole-genome similarity -- it is not an obstacle to work around.
    cmd = [exe_loc, "triangle", "--sparse", "-t", str(p), '-o', out_file,
           '-l', glist, '-s', str(screen), '--min-af', str(min_af)]
    if extra_cmd != "":
        cmd += extra_cmd.split(' ')
    # --diagonal adds a self-comparison row for every genome skani managed to
    # read. Without it, a genome skani skipped is indistinguishable from one with
    # no edges (see primary_cluster_skani_sparse).
    if '--diagonal' not in cmd:
        cmd.append('--diagonal')

    logging.debug(' '.join(cmd) + ' ' + code)

    if ('wd' in kwargs) and (kwargs.get('debug', False)):
        logdir = kwargs.get('wd').get_dir('cmd_logs')
    else:
        logdir = False
    drep.thread_cmds([cmd], shell=False, logdir=logdir, t=1)

    # skani writes nothing if it can't read any of the genomes, or if it's too
    # old to know --diagonal; don't let that surface as a FileNotFoundError.
    if not os.path.isfile(out_file):
        msg = ("skani triangle --sparse wrote no output ({0}). Either skani could not "
               "read any of the {1} genomes as FASTA/FASTQ, or skani is older than "
               "v0.2.2 and doesn't support --diagonal. Run with --debug to keep "
               "skani's log in log/cmd_logs/.").format(_skani_version(exe_loc), len(genome_list))
        logging.error(msg)
        raise ValueError(msg)

    return out_file


SKANI_MIN_VERSION = (0, 2, 2)


def _parse_skani_version(text):
    '''
    Return the (major, minor, patch) version in `skani --version` output, or None.
    '''
    m = re.search(r'(\d+)\.(\d+)\.(\d+)', text or '')
    return tuple(int(x) for x in m.groups()) if m else None


def check_skani_version(exe_loc):
    '''
    Stop with a clear error if skani is older than SKANI_MIN_VERSION (needed for
    --diagonal). If the version can't be read, warn and carry on.
    '''
    text = _skani_version(exe_loc)
    version = _parse_skani_version(text)
    need = '.'.join(str(x) for x in SKANI_MIN_VERSION)
    if version is None:
        logging.warning("Couldn't read the skani version ({0}); dRep needs skani v{1} "
                        "or newer.".format(text, need))
        return
    if version < SKANI_MIN_VERSION:
        msg = ("{0} at {1} is too old: dRep needs skani v{2} or newer (for "
               "--diagonal). Please update skani.").format(text, exe_loc, need)
        logging.error(msg)
        raise ValueError(msg)


def _skani_version(exe_loc):
    try:
        out = subprocess.run([exe_loc, '--version'], capture_output=True, text=True, timeout=60)
        return out.stdout.strip() or 'unknown skani version'
    except Exception:
        return 'unknown skani version'


def _make_glist(genomes, floc):
    o = open(floc, 'w')
    for g in genomes:
        loc = os.path.abspath(g)
        assert os.path.isfile(g)
        o.write(loc + '\n')
    o.close()
    return floc


def run_pairwise_gANI(bdb, gANI_folder, prod_folder, **kwargs):
    '''
    Run pairwise gANI on a list of Genomes

    Args:
        bdb: DataFrame with ['genome', 'location']
        gANI_folder: folder to store gANI output
        prod_folder: folder containing prodigal output from genomes (will run if needed)

    Keyword arguments:
        debug: log all of the commands
        wd: if you want to log commands, you also need the wd
        processors: threads to use

    Returns:
        DataFrame: Ndb for gANI
    '''
    p = kwargs.get('processors',6)
    gANI_exe = drep.get_exe('ANIcalculator')
    genomes = bdb['location'].tolist()

    # Make folders
    if not os.path.exists(gANI_folder):
        os.makedirs(gANI_folder)
    if not os.path.exists(prod_folder):
        os.makedirs(prod_folder)

    # Remove crap folders- they shouldn't exist and if they do it messes things up
    crap_folders = glob.glob(gANI_folder + '*.gANITEMP')
    for crap_folder in crap_folders:
        if os.path.exists(crap_folder):
            shutil.rmtree(crap_folder)

    # Run prodigal
    logging.debug("Running prodigal...")
    drep.d_filter.run_prodigal(bdb['location'].tolist(), prod_folder, **kwargs)

    # Gen gANI commands
    logging.debug("Running gANI...")
    cmds = []
    files = []
    for i, g1 in enumerate(genomes):
        # Make it so each reference is it's own folder, to spread out .delta files
        cur_folder = os.path.join(gANI_folder, drep.d_cluster.utils._get_genome_name_from_fasta(g1))
        if not os.path.exists(cur_folder):
            os.makedirs(cur_folder)

        for j, g2 in enumerate(genomes):
            if i > j:
                name1= drep.d_cluster.utils._get_genome_name_from_fasta(g1)
                name2= drep.d_cluster.utils._get_genome_name_from_fasta(g2)
                file_name = "{0}/{1}_vs_{2}.gANI".format(cur_folder,
                            name1, name2)
                files.append(file_name)

                # If the file doesn't already exist, add it to what needs to be run
                if not os.path.isfile(file_name):
                    fna1 = "{0}.fna".format(os.path.join(prod_folder,name1))
                    fna2 = "{0}.fna".format(os.path.join(prod_folder,name2))
                    cmds.append(drep.d_cluster.utils.gen_gANI_cmd(file_name,fna1,fna2,gANI_exe))

    # Run commands
    if len(cmds) > 0:
        logging.debug('Running gANI commands: {0}'.format('\n'.join([' '.join(x) for x in cmds])))
        if ('wd' in kwargs) and (kwargs.get('debug', False) == True):
            logdir = kwargs.get('wd').get_dir('cmd_logs')
        else:
            logdir = False
            #logdir = "/home/mattolm/Programs/drep/tests/test_backend/logs/"
        drep.thread_cmds(cmds, logdir=logdir, t=int(p))

    else:
        logging.debug("gANI already run- will not re-run")

    # Pdrep.d_cluster.utils.arse output
    df = drep.d_cluster.utils.process_gani_files(files)

    # Add self-comparisons if there is only one genome
    if len(genomes) == 1:
        Table = {'querry':[],'reference':[],'ani':[],'alignment_coverage':[]}
        for g in genomes:
            Table['reference'].append(drep.d_cluster.utils._get_genome_name_from_fasta(g))
            Table['querry'].append(drep.d_cluster.utils._get_genome_name_from_fasta(g))
            Table['ani'].append(1)
            Table['alignment_coverage'].append(1)
        d = pd.DataFrame(Table)
        df = pd.concat([df,d],ignore_index=True)

    return df


def run_pairwise_goANI(bdb, goANI_folder, prod_folder, **kwargs):
    '''
    Run pairwise goANI on a list of Genomes

    Args:
        bdb: DataFrame with ['genome', 'location']
        goANI_folder: folder to store gANI output
        prod_folder: folder containing prodigal output from genomes (will run if needed)

    Keyword arguments:
        debug: log all of the commands
        wd: if you want to log commands, you also need the wd
        processors: threads to use

    Returns:
        DataFrame: Ndb for gANI
    '''
    p = kwargs.get('processors',6)
    nsimscan_exe = drep.get_exe('nsimscan')
    genomes = bdb['location'].tolist()

    # Make folders
    if not os.path.exists(goANI_folder):
        os.makedirs(goANI_folder)
    if not os.path.exists(prod_folder):
        os.makedirs(prod_folder)

    # Run prodigal
    logging.debug("Running prodigal...")
    drep.d_filter.run_prodigal(bdb['location'].tolist(), prod_folder, **kwargs)

    # Gen gANI commands
    logging.debug("Running goANI...")
    cmds = []
    files = []
    for i, g1 in enumerate(genomes):
        # Make it so each reference is it's own folder, to spread out .delta files
        cur_folder = os.path.join(goANI_folder, drep.d_cluster.utils._get_genome_name_from_fasta(g1))
        if not os.path.exists(cur_folder):
            os.makedirs(cur_folder)

        for j, g2 in enumerate(genomes):
            if i != j:
                name1= drep.d_cluster.utils._get_genome_name_from_fasta(g1)
                name2= drep.d_cluster.utils._get_genome_name_from_fasta(g2)
                file_name = "{0}/{1}_vs_{2}.sim".format(cur_folder,
                            name1, name2)
                files.append(file_name)

                # If the file doesn't already exist, add it to what needs to be run
                if not os.path.isfile(file_name):
                    fna1 = "{0}.fna".format(os.path.join(prod_folder,name1))
                    fna2 = "{0}.fna".format(os.path.join(prod_folder,name2))
                    cmds.append(drep.d_cluster.utils.gen_goANI_cmd(file_name,fna1,fna2,nsimscan_exe))

    # Run commands
    if len(cmds) > 0:
        logging.debug('Running goANI commands: {0}'.format('\n'.join([' '.join(x) for x in cmds])))
        if ('wd' in kwargs) and (kwargs.get('debug', False) == True):
            logdir = kwargs.get('wd').get_dir('cmd_logs')
        else:
            logdir = False
            #logdir = "/home/mattolm/Programs/drep/tests/test_backend/logs/"
        drep.thread_cmds(cmds, logdir=logdir, t=int(p))

    else:
        logging.debug("goANI already run- will not re-run")

    # Parse output
    df = drep.d_cluster.utils.process_goani_files(files)

    # Add self-comparisons if there is only one genome
    if len(genomes) == 1:
        Table = {'querry':[],'reference':[],'ani':[],'alignment_coverage':[]}
        for g in genomes:
            Table['reference'].append(drep.d_cluster.utils._get_genome_name_from_fasta(g))
            Table['querry'].append(drep.d_cluster.utils._get_genome_name_from_fasta(g))
            Table['ani'].append(1)
            Table['alignment_coverage'].append(1)
        d = pd.DataFrame(Table)
        df = pd.concat([df,d],ignore_index=True)

    return df


def parse_gani_file(file):
    '''
    Parse gANI file, return dictionary of results

    Args:
        file: location of gANI file

    Returns:
        dict: results in the gANI file
    '''
    try:
        x = pd.read_table(file)
    except:
        logging.error('gANI file {0} does not exist. The most likely reason is that '.format(file)\
            + 'one of the genomes has a .fasta header than gANI doesnt like.'\
            + ' Known issues include having a header over 160 characaters long, or any '\
            + 'kind of special character besides "_" (including ".", ":", and "-").'\
            + ' To fix this error either use ANIn (which is not as picky with fasta headers)'\
            + ', or fix the .fasta headers to conform to those rules.')
        sys.exit()
    x = x.rename(columns={'GENOME1':'reference','GENOME2':'querry','AF(1->2)':'rq_coverage',
                        'AF(2->1)':'qr_coverage','ANI(1->2)':'rq_ani','ANI(2->1)':'qr_ani'})
    dict = x.to_dict(orient='list')
    dict = {k:v[0] for k,v in dict.items()}
    dict['reference'] = dict['reference'][:-4]
    dict['querry'] = dict['querry'][:-4]
    return dict


def parse_nsim_file(file):
    '''
    Parse nsim file, return dictionary of results and gene datatable

    Args:
        file: location of nsimscan file

    Returns:
        dict: results in the gANI file
        db: gene-based alignment results
    '''
    # Load
    db = pd.read_csv(file, sep='\t')

    if len(db) == 0:
        logging.warning("File {0} is empty, indicating a nsimscan failure! Run with --debug and check the log folder for details".format(file))

        return _summarize_nsimsan(db)

    db = db.rename(columns={'#qry_id':'qry_id', '#Q_id':'qry_id', 'S_id':'sbj_id', 'trg_len':'sbj_len'})

    # Filter
    try:
        db = _filter_nsimscan(db)
    except:
        print("ERROR! FILE {0}".format(file))
        print(db)
        return _summarize_nsimsan(pd.DataFrame())

    # Make summary results
    x = _summarize_nsimsan(db)

    return x


def _filter_nsimscan(db1, minAF=0.7, minANI=70):
    '''
    Filter a single nsim scan file
    '''
    db1 = db1.sort_values(['al_len','qry_id', 'sbj_id'], ascending=False)

    # Filter like gANI
    db1['af'] = [a/min(o,t) for a,o,t in zip(db1['al_len'],
                                             db1['qry_len'],
                                             db1['sbj_len'])]
    db1 = db1[(db1['af'] >= minAF) & (db1['p_inden'] >= minANI)]

    return db1


def _summarize_nsimsan(db):
    '''
    Take all those aligned genes and return a summary ANI
    '''
    table = {}
    if len(db) > 0:
        table['ani'] = sum([p * l for p, l in zip(db['p_inden'], db['al_len'])]) \
                        / db['al_len'].sum()
        table['af'] = db['al_len'].sum() / db['qry_len'].sum()
    else:
        table['ani'] = 0
        table['af'] = 0

    return table


def gen_nucmer_cmd(prefix,ref,querry,c='65',noextend=False,maxgap='90',method='mum'):
    '''
    Generate command to run with nucmer

    Args:
        prefix: desired output name (will have .delta appended)
        ref: location of reference genome
        querry: location of querry genomes

    Keyword args:
        c: c value
        noextend: either True or False
        maxgap: maxgap
        method: detault is 'mum'

    Returns:
        list: command to run number
    '''
    cmd = ['nucmer','--' + method,'-p',prefix,'-c',str(c),'-g',str(maxgap)]
    if noextend: cmd.append('--noextend')
    cmd += [ref,querry]
    return cmd


def _neutral_genome_links(genomes, folder):
    '''
    Give each genome a neutral name (genome_0.fasta, ...) in folder.

    Uses a hard link, or a copy when that isn't possible (e.g. a different
    filesystem). Not a symlink: MUMmer 4's nucmer resolves symlinks and writes
    the real path into the .delta header, so the user's file name would reach
    MUMmer anyway (and a space in it breaks delta-filter).

    Returns:
        dict: genome location -> neutral file
    '''
    if not os.path.exists(folder):
        os.makedirs(folder)
    links = {}
    for i, g in enumerate(genomes):
        link = os.path.join(folder, 'genome_{0}.fasta{1}'.format(i, '.gz' if g.endswith('.gz') else ''))
        _neutral_copy(g, link)
        links[g] = link
    return links


def _neutral_copy(src, dest):
    '''
    Hard link src to dest, or copy it if a hard link isn't possible.
    '''
    if os.path.lexists(dest):
        os.remove(dest)
    try:
        os.link(os.path.realpath(src), dest)
    except OSError:
        shutil.copyfile(src, dest)


def gen_animf_cmd(prefix,ref,querry, nucmer_prefix=None, **kwargs):
    '''
    return the ANImf commands: [nucmer cmd, filter cmd], two argument lists to
    run in order (never joined into a shell string, since the genome paths come
    from user data)

    Args:
        prefix: desired file output name; the filtered result is
            prefix + '.delta.filtered'
        ref: location of reference genome
        querry: location of querry genome
        nucmer_prefix: name nucmer writes its .delta to (default: prefix).
            Never pass user-controlled names here; see run_pairwise_ANImf

    Keyword args:
        all: passed on to gen_nucmer_cmd

    Returns:
        list: [nucmer cmd, filter cmd]
    '''
    if nucmer_prefix is None:
        nucmer_prefix = prefix

    nucmer_cmd = gen_nucmer_cmd(nucmer_prefix,ref,querry, **kwargs)

    out = prefix + '.delta.filtered'

    filter_cmd = gen_filter_cmd(nucmer_prefix + '.delta', out)
    return [nucmer_cmd, filter_cmd]


def gen_filter_cmd(delta, out):
    '''
    return delta-filter command

    Args:
        delta: desired .delta file to filter
        out: desired output file

    Returns:
        list: cmd to run
    '''
    cmd = ["delta-filter", '-r', '-q', delta, '>', out]
    return cmd


def _gen_nomash_cdb(Bdb):
    '''
    From Bdb, just add a column of 'primary_cluster' = 0

    Args:
        Bdb: dataframe with [genome, location]

    Returns:
        DataFrame: Cdb
    '''
    Cdb = Bdb.copy()
    Cdb['primary_cluster'] = 0
    return Cdb


def add_avani(db):
    '''
    add a column titled 'av_ani' to the passed in dataframe

    dataframe must have rows reference, querey, and ani

    Args:
        db: dataframe
    '''

    # Vectorized: this used to iterrows() into a string-keyed dict, which took
    # hours and hundreds of GB once a single primary cluster held tens of
    # thousands of genomes (issue #308). Each (reference, querry) pair is encoded
    # as one integer so its reverse can be looked up in bulk.
    logging.debug('averaging reciprocal ANI values')
    ref = db['reference'].values
    qry = db['querry'].values
    names = pd.Index(pd.unique(np.concatenate([ref, qry])))
    n = len(names)
    r = names.get_indexer(ref).astype(np.int64)
    q = names.get_indexer(qry).astype(np.int64)

    # When a pair appears more than once the last value wins, as before
    ani = pd.Series(db['ani'].values, index=r * n + q)
    ani = ani[~ani.index.duplicated(keep='last')]
    forward = ani.reindex(r * n + q).values
    reverse = ani.reindex(q * n + r).values

    same = r == q
    missing = ~np.isin(q * n + r, ani.index.values) & ~same
    if missing.any():
        i = np.argmax(missing)
        raise KeyError("{0}-vs-{1}".format(ref[i], qry[i]))

    db['av_ani'] = np.where(same, 1, (forward + reverse) / 2)

    logging.debug('averageing done')


def _nucmer_preset(preset):
    '''
    Return the values from a nucmer 'preset'

    Args:
        preset: either "tight" or "normal"

    Returns:
        list: [c, n_maxgap, n_noextend, n_method]
    '''
    assert preset in ['tight','normal']

    if preset == 'tight':
        return 65, 1, True, 'mum'

    elif preset == 'normal':
        return 65, 90, False, 'mum'