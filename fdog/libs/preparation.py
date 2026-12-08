# -*- coding: utf-8 -*-

#######################################################################
# Copyright (C) 2022 Vinh Tran
#
#  This file is part of fDOG tool https://github.com/BIONF/fDOG
#
#  This script is distributed in the hope that it will be useful,
#  but WITHOUT ANY WARRANTY; without even the implied warranty of
#  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
#  GNU General Public License <http://www.gnu.org/licenses/> for
#  more details
#
#  Contact: tran@bio.uni-frankfurt.de
#
#######################################################################

import sys
import os
import subprocess
from pathlib import Path
from Bio import SeqIO
from ete4 import NCBITaxa

import fdog.libs.zzz as general_fn
import fdog.libs.fasta as fasta_fn
import fdog.libs.blast as blast_fn
import fdog.libs.output as output_fn
import fdog.libs.tree as tree_fn


##### FUNCTIONS FOR DATA/INPUT PREPARATION #####

def parsing_paths(args):
    """ Getting path to hmm core set, coreTaxa_dir, searchTaxa_dir and annotation_dir"""
    (pathFile, outpath, hmmpath, corepath, searchpath, annopath) = args
    ### get fdog and data path
    data_path = ''
    fdog_path = os.path.realpath(__file__).replace('/libs/preparation.py','')
    pathconfigFile = fdog_path + '/bin/pathconfig.yml'
    if not os.path.exists(pathconfigFile):
        sys.exit(
            f'No pathconfig.yml found at {pathconfigFile}. Please run fdog.setup '
            + '(https://github.com/BIONF/fDOG/wiki/Installation#setup-fdog).')

    if pathFile:
        pathconfigFile = os.path.abspath(pathFile)

    cfg = general_fn.load_config(pathconfigFile)
    try:
        data_path = cfg['datapath']
    except:
        data_path = os.getcwd()

    if hmmpath == '':
        hmmpath = outpath + '/core_orthologs'
        Path(hmmpath).mkdir(parents = True, exist_ok = True)

    if corepath == '':
        try:
            corepath = cfg['corepath']
        except:
            corepath = data_path + '/coreTaxa_dir'
        general_fn.check_file_exist(corepath)
    if searchpath == '':
        try:
            searchpath = cfg['searchpath']
        except:
            searchpath = data_path + '/searchTaxa_dir'
        general_fn.check_file_exist(searchpath)
    if annopath == '':
        try:
            annopath = cfg['annopath']
        except:
            annopath = data_path + '/annotation_dir'
        general_fn.check_file_exist(annopath)
    return(hmmpath, corepath, searchpath, annopath)


def check_input(args):
    (seqFile, refspec, outpath, hmmpath, corepath,
        searchpath, annopath, pathFile) = args
    fdog_path = os.path.realpath(__file__).replace('/libs/preparation.py','')
    # create output directory
    Path(outpath).mkdir(parents = True, exist_ok = True)
    Path(hmmpath).mkdir(parents = True, exist_ok = True)
    # check path existing
    hmmpath, corepath, searchpath, annopath = parsing_paths(
        [pathFile, outpath, hmmpath, corepath, searchpath, annopath])
    for path in [hmmpath, corepath, searchpath, annopath]:
        general_fn.check_file_exist(path)
    # check for seqFile
    if not os.path.exists(os.path.abspath(seqFile)):
        if not os.path.exists(fdog_path + '/data/' + seqFile):
            sys.exit(
                'ERROR: %s not found in %s or %s'
                % (seqFile, os.getcwd(), fdog_path + '/data/'))
        else:
            seqFile = fdog_path + '/data/' + seqFile
    else:
        seqFile = os.path.abspath(seqFile)
    # check refspec
    if not os.path.exists(os.path.abspath(corepath+'/'+refspec)):
        exit('ERROR: Reference taxon %s not found in %s' % (refspec, corepath))
    return (seqFile, hmmpath, corepath, searchpath, annopath)


def check_blast_version(corepath, refspec):
    """ Check if blast DBs in corepath is compatible with blastp version """
    fdog_path = os.path.realpath(__file__).replace('/libs/preparation.py', '')
    query = os.path.join(fdog_path, 'data', 'infile.fa')
    blast_db = os.path.join(corepath, refspec, refspec)
    try:
        cmd = ["blastp", "-query", query, "-db", blast_db]
        result = subprocess.run(cmd, capture_output=True, text=True, check=True)
    except subprocess.CalledProcessError as e:
        sys.exit(f"ERROR: Error running BLAST (probably conflict with BLAST DB versions)\n{e.stderr}")


def check_ranks_core_taxa(corepath, refspec, minDist, maxDist):
    """ Check if refspec (or all core taxa) have a valid minDist and maxDist tax ID
    Return 2 dictionaries of taxa for invalid minDist and maxDist, where
    keys is taxon name and value is the next valid rank
    """
    invalid_minDist = []
    invalid_maxDist = []
    ncbi = NCBITaxa()
    rank_list = ['species', 'genus', 'family', 'order', 'class', 'phylum', 'kingdom', 'superkingdom']
    suggest_minIndex = rank_list.index(minDist)
    suggest_maxIndex = rank_list.index(maxDist)
    for f in os.listdir(corepath):
        if f == refspec: # remove this if need to check for all core taxa
            if os.path.isdir(f'{corepath}/{f}'):
                id = f.split('@')[1]
                lineage = ncbi.get_lineage(id)
                ranks = ncbi.get_rank(lineage)
                if len(general_fn.matching_elements(ranks, minDist)) < 1:
                    invalid_minDist.append(f)
                    index_minDist = rank_list.index(minDist) + 1
                    while index_minDist < len(rank_list):
                        if len(general_fn.matching_elements(ranks, rank_list[index_minDist])) > 0:
                            if index_minDist > suggest_minIndex:
                                suggest_minIndex = index_minDist
                            break
                        index_minDist += 1
                if len(general_fn.matching_elements(ranks, maxDist)) < 1:
                    invalid_maxDist.append(f)
                    index_maxDist = rank_list.index(maxDist) + 1
                    while index_maxDist < len(rank_list):
                        if len(general_fn.matching_elements(ranks, rank_list[index_maxDist])) > 0:
                            if index_maxDist > suggest_maxIndex:
                                suggest_maxIndex = index_maxDist
                            break
                        index_maxDist += 1
    return(invalid_minDist, invalid_maxDist, rank_list[suggest_minIndex], rank_list[suggest_maxIndex])


def get_seed_id_from_fa(core_fa, refspec):
    """ Get seed ID from core ortholog fasta file
    (used if --reuseCore option is specified)
    """
    core_seqs = SeqIO.to_dict((SeqIO.parse(open(core_fa), 'fasta')))
    core_ids = core_seqs.keys()
    seed_id = [s for s in core_ids if refspec in s][0].split('|')[-1]
    return(seed_id)


def get_seed_ids_from_fa(core_fa, refspec):
    """ Get the IDs of ALL sequences of the reference species in the core
    ortholog fasta file, in the order in which they appear in the file
    (used if --allRefCopies is specified together with --reuseCore).
    The order of the file is the order in which the genes are tried as seed
    in the co-ortholog test (step 4b), i.e. the preferred gene comes first.
    """
    seed_ids = []
    for s in SeqIO.parse(open(core_fa), 'fasta'):
        tmp = s.id.split('|')
        if len(tmp) > 2 and tmp[1] == refspec:
            seed_ids.append(tmp[-1])
    if len(seed_ids) == 0:
        # fall back to the matching rule of get_seed_id_from_fa
        seed_ids = [get_seed_id_from_fa(core_fa, refspec)]
    return(seed_ids)


def identify_seed_id(seqFile, refspec, corepath, debug, silentOff):
    """ Identify seed ID in reference protein set using BLAST
    If the header of the seed fasta seq if found in the refspec proteome, then
    if can be directly used. Otherwise do blast search. If the return blast hit
    is longer/shorter than the seed sequence by 10 amino acids, fDOG will stop
    """
    refspec_db = '%s/%s/%s' % (corepath, refspec, refspec)
    # first check if input seed ID existiert in refspec genome
    refspec_fa = fasta_fn.read_fasta('%s.fa' % refspec_db)
    seed_fa = SeqIO.parse(open(seqFile),'fasta')
    for seed in seed_fa:
        try:
            if len(refspec_fa.fetch(seed.id)) == len(seed.seq):
                return(seed.id)
        except:
            output_fn.print_debug(debug, 'Identify seed ID', 'Input seed ID not found!')
    # otherwise, perform blast search
    blast_xml = blast_fn.do_blastsearch(seqFile, refspec_db, evalBlast = 0.001, cpus = 1)
    if not blast_xml:
        print(f'ERROR: No blast output!')
        print(f'You can check it by running:\nblastp -query {seqFile} -db {corepath}/{refspec}/{refspec} -evalue 0.001 -outfmt 7')
        sys.exit()
    blast_out = blast_fn.parse_blast_xml(blast_xml)
    if len(blast_out['hits']) < 1:
        print(f'ERROR: Cannot find seed sequence {blast_out["query"]} in genome of reference species (No blast hit was found)!')
        print(f'You can check it by running:\nblastp -query {seqFile} -db {corepath}/{refspec}/{refspec} -evalue 0.001 -outfmt 7')
        sys.exit()
    for hit in blast_out['hits']:
        if blast_out['hits'][hit]['align_len'] == blast_out['query_len']:
            return(hit)
        elif abs(int(blast_out['hits'][hit]['align_len']) - int(blast_out['query_len'])) < 10:
            output_fn.print_stdout(silentOff, 'WARNING: Found seed sequence shorter/longer than input!')
            return(hit)
        else:
            print(f'ERROR: Cannot find seed sequence {blast_out["query"]} in genome of reference species (blast hit is much longer/shorter than seed)!')
            print(f'You can check it by running:\nblastp -query {seqFile} -db {corepath}/{refspec}/{refspec} -evalue 0.001 -outfmt 7')
            sys.exit()
