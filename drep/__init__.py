#!/usr/bin/env python3

from subprocess import call
import os
# from Bio import SeqIO
import shutil
import multiprocessing
import multiprocessing.dummy
import datetime

import drep.d_filter
import drep.d_cluster
import drep.d_bonus

def run_cmd(cmd, dry=False, shell=False, logdir=False):
    '''
    Run a command as an argument list, never through a shell.

    Genome file names come from users' data, so they must never be interpreted
    by a shell (a name like `bin_$(cmd).fna` would run `cmd`). Two shell
    features are supported without one:

    * a list ending in `'>', path` sends the command's stdout to `path`
    * a list of argument lists runs each command in turn

    Args:
        cmd: argument list, or list of argument lists
        dry: just print the command
        shell: must be False; kept so old calls fail loudly instead of
            silently running through a shell
        logdir: if set, write the command, stdout and stderr here
    '''
    if shell:
        raise ValueError("dRep no longer runs commands through a shell; pass an argument list")
    if isinstance(cmd, str):
        raise TypeError("run_cmd needs an argument list, not a string: {0}".format(cmd))

    # A list of commands: run them in order
    if len(cmd) > 0 and isinstance(cmd[0], (list, tuple)):
        for c in cmd:
            run_cmd(c, dry=dry, logdir=logdir)
        return

    cmd = [str(x) for x in cmd]
    args, out_file = _split_redirect(cmd)

    # if dry, just print cmd
    if dry:
        print(' '.join(cmd))
        return

    # figure out what files you're going to store the output
    if logdir == False:
        sto = open(os.devnull, 'w')
        ste = open(os.devnull, 'w')
    else:
        uniq_filename = str(datetime.datetime.now().date()) + '_' + \
            str(datetime.datetime.now().time()).replace(':', '.')
        sto = open(os.path.join(logdir + uniq_filename + '.STDOUT'), 'w')
        ste = open(os.path.join(logdir + uniq_filename + '.STDERR'), 'w')

        # log the command
        with open(os.path.join(logdir + uniq_filename + '.CMD'), 'w') as now:
            now.write(' '.join(cmd) + '\n')

    if out_file is not None:
        sto.close()
        sto = open(out_file, 'w')

    # run the command
    try:
        call(args, stdout=sto, stderr=ste)
    finally:
        sto.close()
        ste.close()
    return


def _split_redirect(cmd):
    '''
    Split `[..., '>', path]` into (args, path); (cmd, None) if there's no '>'.
    '''
    if len(cmd) >= 2 and cmd[-2] == '>':
        return cmd[:-2], cmd[-1]
    if '>' in cmd:
        raise ValueError("'>' is only supported as the second-to-last item: {0}".format(cmd))
    return cmd, None

def thread_cmd_wrapper(tup):
    run_cmd(*tup)

def thread_cmds(cmds, dry=False, shell=False, logdir=False, t=10):
    pool = multiprocessing.dummy.Pool(processes=t)
    tups = [(cmd, dry, shell, logdir) for cmd in cmds]
    pool.map(thread_cmd_wrapper, tups)
    pool.close()
    pool.join()
    return

def make_dir(outdirname,dry=False,overwrite=False):
    if dry:
        return
    if os.path.exists(outdirname):
        if overwrite:
            pass
            #shutil.rmtree(outdirname, ignore_errors=True)
            #os.makedirs(outdirname)
        else:
            raise ValueError("{0} already exsists! Will not overwrite with current settings".\
                            format(outdirname))
    else:
        os.makedirs(outdirname)

def clobber_dir(outdirname,dry=False,overwrite=False):
    if dry:
        return
    if os.path.exists(outdirname):
        if overwrite:
            shutil.rmtree(outdirname, ignore_errors=True)
            os.makedirs(outdirname)
        else:
            raise ValueError("{0} already exsists! Will not overwrite with current settings".\
                            format(outdirname))
    else:
        os.makedirs(outdirname)

def get_exe(name):
    '''
    Given the name of a program, return the path to the exe if I can find it

    Args:
        name: name of program

    Returns:
        string: location to program exe
    '''
    loc, works = drep.d_bonus.find_program(name)
    if works == False:
        raise ValueError("{0} isn't working- make sure its installed".format(name))
    return loc
