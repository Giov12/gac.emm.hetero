#!/usr/bin/env python3

#
# this helper script is modeled off of synolog_fasta.py
#

import argparse
import sys
import os
import gzip
import textwrap
import threading
import queue
from   glob import glob
from   typing import TextIO
from   collections import defaultdict
from   concurrent.futures import ThreadPoolExecutor, as_completed

# globals
path_tsv    = ''
sppCache    = ''
outPath     = ''
ortho_tsv   = ''
numThreads  = 1
completed   = queue.Queue()
totalCount  = 0
curCount    = 0
path_map    = {} # org -> path to cds file
singleCopy  = False
Writer      = None
lock        = None

#############################################################################################################################
#                                                      Classes                                                              #
#############################################################################################################################

class Seq:
    __slots__ = ("header", "seq")
    def __init__(self, header: str, seq: str) -> None:
        self.header = header
        self.seq    = seq

    def __len__(self) -> int:
        return len(self.seq)

class GENE:

    __slots__ = ("id", "grp", "transcripts", "records")
    
    def __init__(self, id_: str, orthogroup) -> None:
        self.id          = id_
        self.grp         = orthogroup
        self.transcripts = set()
        self.records     = list()

    def process(self, transcript: str) -> None:
        self.transcripts.discard(transcript)

    def done(self) -> bool:
        return len(self.transcripts) == 0
    
    def has_records(self) -> bool:
        return len(self.records) > 0
    
    def submit(self, org: str, incr: int) -> None:
        # add this gene to the orthogroup
        self.grp.add_mem(org, self, incr)

class OrthoGroup:

    __slots__ = ("id", "queue", "totCnt", "curCnt", "outpath", "mems")

    def __init__(self, groupID: str, queue_) -> None:
        self.id      = groupID
        self.queue   = queue_ # reference to completed
        self.totCnt  = 0      # total count
        self.curCnt  = 0      # current count
        self.outpath = ''
        self.mems    = defaultdict(list) # org -> elements

    def increment(self) -> None:
        self.totCnt += 1

    def rename(self) -> None:
        global curCount

        os.rename(f"{self.outpath}/Tmp{self.id}.fa", 
                  f"{self.outpath}/Orthogroup{self.id}.fa")    
        curCount += 1
    
    def write(self, org: str, gene: GENE) -> None:
        grpId = self.id
        tmp   = f"{self.outpath}/Tmp{grpId}.fa"
        op    = 'w' if self.curCnt == 1 else 'a'
        fh    = open(tmp, op)
        for rec in gene.records:
            header = rec.header + f" ({org}, {gene.id})\n"
            seq    = textwrap.fill(rec.seq, width=60) + '\n'
            fh.write(header)
            fh.write(seq)
        
        fh.close()
        gene.records.clear()

        # that was the last gene to add
        if (self.totCnt == self.curCnt):
            self.rename()

    def add_mem(self, org: str, gene: GENE, incr: int) -> None:

        global lock

        #
        # ensure the shared orthogroup is incremented 
        # one-thread at a time
        #

        if (lock != None):
            lock.acquire()

        self.curCnt += incr

        if (self.outpath == ''):
            self.mems[org].append(gene)    
        
            # we have processed all transcripts
            if (self.totCnt == self.curCnt):
                self.queue.put(self)
        else:
            self.write(org, gene)

        if (lock != None):
            lock.release()

    def clear(self) -> None:
        self.mems.clear()

    def has_remaining(self) -> bool:
        return self.curCnt < self.totCnt
    
    def flush(self):
        self.queue.put(self)
     
class Org:

    __slots__ = ("id", "genes", "transcripts", "_left", "_pairs")

    def __init__(self, id_ : str) -> None:
        self.id          = id_
        self.genes       = dict() # gene id -> Gene
        self.transcripts = dict() # transcript id -> gene id
        self._left       = set()  # genes needing prot ids

    def add_gene(self, gene_id: str, orthogroup: OrthoGroup) -> None:
        self.genes[gene_id] = GENE(gene_id, orthogroup)
        self._left.add(gene_id)

    def add_pair(self, gene_id: str, dup_id: str, blockID: str) -> None:

        if (gene_id not in self.genes):
            self.genes[gene_id] = GENE(gene_id, None)
            self._left.add(gene_id)
        
        if (dup_id not in self.genes):
            self.genes[dup_id] = GENE(dup_id, None)
            self._left.add(dup_id)

        self._pairs.append((gene_id, dup_id, int(blockID)))

    def add_transcript(self, gene_id: str, rec_id: str) -> None:
        self.genes[gene_id].transcripts.add(rec_id)
        self.transcripts[rec_id] = gene_id
        self._left.discard(gene_id)

    def has_remaining(self) -> bool:
        return len(self._left) > 0

    def rem_count(self) -> int:
        return len(self._left)
    
    def get_remaining(self) -> str:
        return ','.join(self._left)
    
    def add_record(self, id_: str, header: str, seq: str) -> None:
        gene_id = self.transcripts[id_]  # id_ is a protein/transcript id
        rec     = Seq(header, seq)
        gene    = self.genes[gene_id]

        # we have processed this record
        gene.process(id_)

        if (len(gene.records) == 0):
            gene.records.append(rec)
        elif (len(gene.records[0]) < len(rec)):
            # replace the current id
            gene.records[0] = rec
        
        #
        # we have looked at every sequence id
        # and we can now add it to the orthogroup
        #
        if (gene.grp != None and gene.done()):
            gene.submit(self.id, 1)

    def write_remaining(self) -> None:
        for gene in self.genes.values():
            if (gene.done() == False and gene.has_records()):
                gene.submit(self.id, 0)

    def add_remaining(self) -> None:
        for gene in self.genes.values():
            if (gene.done() == False and gene.has_records()):
                gene.submit(self.id, 0)

def set_arguments(args) -> int:
    """helper function to check the required parameters shared across operations"""

    global path_tsv, sppCache, outPath, singleCopy, \
           numThreads, lock, ortho_tsv

    #
    # path check
    #
    if (args.path_tsv == ''):
        msg = "--path_tsv is required"
        sys.exit(msg)
    elif (os.path.isfile(args.path_tsv) == False):
        msg = f"Could not locate file {args.path_tsv}/"
        sys.exit(msg)

    #
    # cache check
    #
    if (args.cache == ''):
        msg = "--cache is required"
        sys.exit(msg)
    elif (os.path.isdir(args.cache) == False):
        msg = f"Could not locate path {args.cache}/"
        sys.exit(msg)
    elif (args.cache[-1] == '/'):
        args.cache = args.cache[:-1]
    
    #
    # outdir check
    #
    if (args.out_path == ''):
        args.out_path = '.'
    elif (os.path.isdir(args.out_path) == False):
        msg = f"Could not locate path {args.out_path}/"
        sys.exit(msg)
    elif (args.out_path[-1] == '/'):
        args.out_path = args.out_path[:-1]

    #
    # orthogroups file check
    #
    if (args.orthogroups != '' or os.path.isfile(args.orthogroups) == False):
        msg = f"Could not locate file {args.orthogroups}/"
        sys.exit(msg)
  
    if (type(args.threads) != int):
        msg = "--threads requires an integer as an argument"
        sys.exit(msg)
    else:
        if (args.threads < 1):
            msg = "--threads must greater than 0"
            sys.exit(msg)
        else:
            args.threads = min(args.threads, os.cpu_count())

    # set the global variables
    path_tsv   = args.path_tsv
    sppCache   = args.cache
    outPath    = args.out_path
    ortho_tsv = args.orthogroups
    numThreads = args.threads

    if (numThreads > 1):
        lock = threading.Lock()

    return 0
    
def parse_command_line() -> int:
    """helper function to get the user's arguments to ensure a proper start"""
    
    desc   = "Generate orthogroup-specific fasta files for CDS Sequences from a different Synolog analysis"
    parser = argparse.ArgumentParser(description=desc)

    #
    # help messages to shorten argument lines
    #
    phelp = "path to directory containing the results generated from synolog [required]"
    chelp = "path to species cache containing the species used in synolog analysis [required]"
    ohelp = "path to the output directory [default: ./]"
    lhelp = "path to a file containing a list of orthogroup IDs to generate a fasta file for"
    thelp = "number of threads [default: 1]"
    shelp = "if set, return all single copy orthogroups from orthogroups.tsv"

    parser.add_argument("--path",        help=phelp, type=str, default='')
    parser.add_argument("--cache",       help=chelp, type=str, default='')
    parser.add_argument("--out-path",    help=ohelp, type=str, default='')
    parser.add_argument("--orthogroups", help=lhelp, type=str, default='')
    parser.add_argument("--threads",     help=thelp, type=int, default=1)
    parser.add_argument("--single-copy", help=shelp, action="store_true")

    args = parser.parse_args()

    if (len(vars(args)) == 0):
        parser.print_help()
        sys.exit()
    
    # now set the global variables
    set_arguments(args)

    return 0

#
# Parsing functions
#
def open_file(infile: str) -> TextIO:
    """helper one liner"""
    return gzip.open(infile, "rt") if infile.endswith(".gz") else open(infile, 'r')

def get_orthogenes() -> int:
    """helper function to create each Org and populate it with the target GEs"""

    global orgs, groupIDs, path, allOGroups, orthogroups, completed, \
           numThreads, outPath, singleCopy

    orthoFile = f"{path}/orthologs.tsv"
    if (os.path.isfile(orthoFile) == False):
        msg = f"Could not locate orthologs.tsv in {path}/"
        sys.exit(msg)

    fh      = open(orthoFile, 'r')
    lineNum = 0
    NColmns = [10, 12]
    count   = 0
    prev    = "-1"
    ogroup  = None

    #
    # if tandem duplicates are include vs not include
    #
    #    with tandems         without tandems
    #    0  -> group id       0 -> group id
    #    1  -> type           1 -> type
    #    2  -> ElementCount   2 -> ElementCount
    #    3  -> OrgCount       3 -> OrgCount
    #    4  -> Org            4 -> Org
    #    5  -> ElementId      5 -> ElementId
    #    6  -> Name           6 -> Name
    #    7  -> CopyNumState   7 -> Chr
    #    8  -> ParalogCount   8 -> StartBp
    #    9  -> Chr            9 -> EndBp
    #    10 -> StartBp
    #    11 -> EndBp
    #

    for line in fh:
        lineNum += 1
        if (len(line) == 0 or line[0] == '#'):
            continue
        fields = line.split('\t')
        Ncol   = len(fields)

        if (Ncol not in NColmns):
            msg = f"Unexpected number of columns found at line {lineNum} in orthologs.tsv\n" + \
                "Expected 12 columns if tandem duplicates included; else 11\n" + \
                f"Offending line: {line}"
            sys.exit(msg) 
    
        groupID = fields[0]

        if (allOGroups == False and groupID not in groupIDs):
            continue
        org     = fields[4]
        gene_id = fields[5]
        added   = False
        retro   = False
        count  += 1

        if (groupID != prev):
            if (ogroup != None):
                if (numThreads == 1):
                    ogroup.outpath = outPath # will be used in single-threaded mode
                orthogroups.append(ogroup)
            # store a reference to this instance
            ogroup = OrthoGroup(groupID, completed)
            prev   = groupID

        for i in range(len(orgs)):
            if (orgs[i].id == org):
                if (singleCopy and Ncol == 12 and fields[7] == 'R'):
                    retro = True
                    break # exclude retro copies
                orgs[i].add_gene(gene_id, ogroup)
                added = True
                break
        if (retro):
            continue
        if (added == False):
            orgs.append(Org(org))
            orgs[-1].add_gene(gene_id, ogroup)

        #
        # internal counter to let know when all genes
        # have been processed
        #
        ogroup.increment()

    fh.close()

    if (ogroup != None):
        if (numThreads == 1):
            ogroup.outpath = outPath
        orthogroups.append(ogroup)

    if (count == 0):
        msg = "Unable to find any orthogroups in orthologs.tsv matching target orthogroups"
        sys.exit(msg)

    global totalCount
    totalCount = len(orthogroups)
    print(f"Total orthogroups to retrieve: {totalCount}", file=sys.stderr)
    print(f"Total number of genetic elements across orthogroups: {count}", file=sys.stderr)
    return 0

def parse_path_tsv() -> int:
    """populate the map from org -> fasta"""

    global path_tsv, path_map

    #
    # expected format
    # org.id -> fasta
    #
    fh = open_file(path_tsv)

    for line in fh:
        if (len(line) == 0 or line[0] == '#' or line == '\n'):
            continue
        fields = line.split('\t')
        assert len(fields) == 2, f"Error: Expected only 2 columns in --path_file.\nOffending line: {line}"
        fasta  = fields[1].strip()
        assert os.path.isfile(fasta), f"Error: Could not locate {fasta} from path file"
        path_map[fields[0]] = fasta

    fh.close()

    assert len(path_map) > 0, f"Error: Did not find any mappings in path file" 

    return 0
def get_annotation(org: str) -> str:
    """grab the annotation file for this org"""

    global sppCache

    gidir  = f"{sppCache}/genome_integrations"
    target = org.split('.')

    if (os.path.isdir(gidir) == False):
        msg = f"genome_integrations directory not found in {sppCache}/\n" + \
               "Was this removed?"
        sys.exit(msg)

    # construct orgID.IntegrationID
    target = target[0] + '.' + target[2]

    anns = glob(f"{gidir}/{target}/*.g*.gz", recursive=True)

    if (len(anns) == 0):
        msg = f"Unable to find an annotation file for {org} in {sppCache}/"
        sys.exit(msg)

    ann = ''
    for an_ in anns:
        annFile = os.path.basename(an_)
        if (annFile.startswith(target)):
            ann = an_
            break

    if (ann == ''):
        msg = f"Unable to find an anotation file matching species id {org} in {sppCache}"
        sys.exit(msg)

    return ann

def get_gene_id(attrb: str) -> str:
    """return the gene_id for this record"""

    fields  = attrb.split(';')
    gene_id = ''
    id_     = ''

    if (len(fields) == 1):
        if ("gene_id" in fields[0]):
            gene_id = fields[0].replace("gene_id", '')
            gene_id = gene_id.strip(' "\n')
        elif ("ID" in fields[0]):
            gene_id = fields[0].replace("ID", '')
            gene_id = gene_id.strip(' "\n=')
        else:
            gene_id = fields[0].strip(' "\n')
        return gene_id
    
    for field in fields:
        field = field.strip(' "')
        if ((field.startswith("gene_id") == False) and (field.startswith("ID") == False)):
            continue
        subfields = field.strip(' "\n,=').split(' ')
        if (len(subfields) == 1 and '=' in subfields[0]):
            subfields = field.strip(' "\n,=').split('=')
        record_id = subfields[-1]
        record_id = record_id.strip(' "\n')

        # hold onto this id if no gene_id found
        if (field[0] == 'I'):
            id_     = record_id
        else:
            gene_id = record_id
            break
            
    if (gene_id == ''):
        gene_id = id_ # assume an ID= was found

    return gene_id

def make_attrb_map(attrb: str) -> dict[str, str]:
    """return the attributes as key value pairs"""

    map    = dict()
    attrb  = attrb.strip(' "\n') # remove new line char
    fields = attrb.split(';')

    for field in fields:
        field = field.strip(' "')
        if (field == ''):
            continue
        idx = field.find(' ') # find index of first space
        if (idx == -1 or idx == len(field) - 1):
            idx = field.find('=')
            if (idx == -1 or idx == len(field) - 1):
                continue
        key = field[:idx]
        key = key.strip(' "')
        val = field[idx + 1:]
        val = val.strip(' "')
        map[key] = val

    return map

def get_org_sequence_ids(org: Org) -> int:
    """grab the protein ids for the genes in org"""

    global lock

    # get the org's annotation
    ann = get_annotation(org.id)

    # now to loop through and parse the annotation
    fh      = open_file(ann)
    lineNum = 0
    curGene = ''
    entries = ["cds", "exon"]

    for line in fh:
        lineNum += 1
        if (len(line) == '' or line[0] == '#'):
            continue

        fields = line.split('\t')
        feat   = fields[2].lower()

        if (feat == "gene"):
            gene_id = get_gene_id(fields[8])
            if (gene_id == ''):
                msg = f"Failed to find a gene_id/ID at line {lineNum} in {ann} for {org.id}"
                if (lock != None):
                    with lock:
                        print(msg, file=sys.stderr)
                else:
                    print(msg, file=sys.stderr)
            if (gene_id in org.genes):
                curGene = gene_id
            else:
                curGene = ''
            continue

        elif (curGene == '' or feat not in entries):
            continue

        attrbMap = make_attrb_map(fields[8])

        if ("protein_id" in attrbMap):
            prot_id = attrbMap["protein_id"]
            if ("protein_version" in attrbMap):
                prot_vs = attrbMap['protein_version']
                prot_id = prot_id + '.' + prot_vs
            org.add_transcript(curGene, prot_id)
        elif ("transcript_id" in attrbMap):
            tran_id = attrbMap["transcript_id"]
            if ("transcript_version" in attrbMap):
                tran_vs = attrbMap["transcript_version"]
                tran_id = tran_id + '.' + tran_vs
            org.add_transcript(curGene, tran_id)
        elif ("Parent" in attrbMap):
            tran_id = attrbMap["Parent"]
            org.add_transcript(curGene, tran_id)

    fh.close()

    if (org.has_remaining()):
        rem = org.get_remaining()
        msg = f"Unable to find elements IDs for {org.id} in {ann} for " + \
               "the following genes: " + rem
        sys.exit(msg)

    return 0

def get_transcript_ids() -> int:
    """helper function to loop through and get the transcript ids for each gene"""

    global orgs, numThreads

    print("Parsing annotations..", end=' ', flush=True, file=sys.stderr)

    with ThreadPoolExecutor(max_workers=numThreads) as executor:
        futures = [executor.submit(get_org_sequence_ids, org) for org in orgs]
        for future in as_completed(futures):
            future.result()

    print("done", file=sys.stderr)
    
    return 0

def get_seq_id(header: str) -> str:
    """return the first characters before any spacing"""

    id_ = ''
    idx = header.find(' ')

    if (idx == -1):
        id_ = header[1:]
    else:
        id_ = header[1:idx]

    return id_

def get_org_sequences(org: Org) -> int:
    """grab the transcripts from the fasta file for the target genes"""

    global curCount, totalCount, path_map

    # get the fasta files
    fasta = path_map[org.id]

    # parse and process:
    fh      = open_file(fasta)
    lineNum = 0
    curRec  = ''
    curHdr  = '' # preserve the header
    curSeq  = list()

    for line in fh:
        if (curCount == totalCount):
            # we have written out all the orthogroups
            break

        lineNum += 1
        if (len(line) == 0 or line[0] == '#'):
            continue
        line = line.strip()
        if (line[0] == '>'):
            if (curRec == ''):
                seqID = get_seq_id(line)
                if (seqID in org.transcripts):
                    curRec = seqID
                    curHdr = line
            else:
                seq = ''.join(curSeq)
                org.add_record(curRec, curHdr, seq)
                # update
                curSeq.clear()
                seq   = ''
                seqID = get_seq_id(line)
                if (seqID in org.transcripts):
                    curRec = seqID
                    curHdr = line
                else:
                    curRec = ''
                    curHdr = ''
        elif (curRec != ''):
            curSeq.append(line)

    fh.close()

    if (curRec != ''):
        seq = ''.join(curSeq)
        org.add_record(curRec, curHdr, seq)

    org.add_remaining()

    return 0

def flush_orthogroups() -> int:
    """flush out all the incomplete orthogroups"""
    
    global orthogroups, curCount, totalCount, completed

    if (curCount == totalCount):
        return 0

    unfinished = list()

    for orthogroup in orthogroups:
        if (orthogroup.has_remaining()):
            orthogroup.flush()
            unfinished.append(orthogroup.id)

    count = len(unfinished)
    if (count > 0):
        print(f"Failed to find all sequences/transcripts in fasta files for members in {count} orthogroups", file=sys.stderr)
        ids_ = ','.join(unfinished)
        print(f"Orthogroups missing sequences/transcripts: {ids_}", file=sys.stderr)

    return 0

def rename_unfinished() -> int:
    """rename the temporary files that are incomplete"""

    global orthogroups, curCount, totalCount

    if (curCount == totalCount):
        return 0
    
    unfinished = list()

    for orthogroup in orthogroups:
        if (orthogroup.has_remaining()):
            orthogroup.rename()
            unfinished.append(orthogroup.id)

    count = len(unfinished)
    if (count > 0):
        print("Failed to find all sequences/transcripts for members in", count, "orthologroups")
        ids_ = ','.join(unfinished)
        print("Orthogroups missing sequences/transcripts:", ids_)

    return 0

def get_sequences() -> int:
    """"helper function to loop through and get all the protein sequences"""

    global orgs, numThreads, Writer, lock, completed

    print("Retrieving sequences..", end=' ', flush=True, file=sys.stderr)
    if (numThreads > 1):
        Writer = threading.Thread(target=set_writer, daemon=True)
        
        Writer.start()

        with ThreadPoolExecutor(max_workers=numThreads - 1) as executor:
            futures = [executor.submit(get_org_sequences, org) for org in orgs]
            for future in as_completed(futures):
                future.result()

        flush_orthogroups() # write out any incomplete groups
        completed.put(OrthoGroup("-1", completed))
        Writer.join() # finish
        
    else:

        orgs.sort(key = lambda x: x.id) # ensure consistency each time

        # the orthogroup themselves will write themselves
        for org in orgs:
            get_org_sequences(org)

        # flush out any remaining genes if not all the transcripts were found
        for org in orgs:
            org.write_remaining()

        rename_unfinished()

    print("done", file=sys.stderr)

    return 0

#
# writing functions for parallelization
#

def set_writer() -> int:
    """helper function to write the orthogroup genes to a single fasta file"""

    global completed, outPath, curCount, totalCount

    while True:
        try:
            ogroup = completed.get(timeout=0.5)
            if (ogroup.id == "-1"):
                break
        except queue.Empty:
            continue
        mems  = ogroup.mems.keys()
        mems  = sorted(mems) # sort to enforce consistency
        grpId = ogroup.id
        ofile = f"{outPath}/Orthogroup{grpId}.fa"
        fh    = open(ofile, 'w')
        for mem in mems:
            genes = ogroup.mems[mem]
            for gene in genes:
                for rec in gene.records:
                    header = rec.header + f" ({mem})\n"
                    seq    = textwrap.fill(rec.seq, width=60) + '\n'
                    fh.write(header)
                    fh.write(seq)
                gene.records.clear()
        fh.close()
        ogroup.clear()
        curCount += 1

    return 0

# main
def main() -> int:
    
    # retrieve the arguments
    parse_command_line()

    # retrieve the orthogroup ids if provided
    get_orthogroups()

    # get the target gene ids
    get_orthogenes()

    # get the target genes' transcripts ids
    get_transcript_ids()

    # now to get all the sequences
    get_sequences()

    return 0
        
if __name__ == '__main__':
    main()
