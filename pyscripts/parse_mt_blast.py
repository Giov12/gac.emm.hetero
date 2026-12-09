#!/usr/bin/env python3

import argparse
import sys
import os
import gzip
from typing import TextIO
from collections import defaultdict

blast_file     = ''
mt_id          = ''
ann_file       = ''
max_dist       = 10_000
min_bp         = 20
min_percent    = 0.70
outName        = "merged_mt_hits.tsv"
mt_neigborhood = dict() # gene_id -> INDEX

class Hit:

    __slots__ = ("query", "qstart", "qend", "sstart", "send")

    def __init__(self, query: str, qstart: int, qend: int, sstart: int, send: int) -> None:
        self.query  = query
        self.qstart = qstart
        self.qend   = qend
        self.sstart = sstart
        self.send   = send
    

def get_arguments() -> int:
    """grab the input files & variables used for merging hits"""

    global blast_file, mt_id, outName, ann_file, max_dist, min_bp, min_percent
    
    desc   = "Merge together blast hits from MT genes"
    parser = argparse.ArgumentParser(description=desc)

    # help messages & description
    bhelp = "Blast output file generated with -outfmt 6"
    ahelp = "Annotation file in GFF3/GTF format"
    rhelp = "Name of MT reference sequence in annotations"
    mhelp = "Maximum distance two hits can be in order to merge them together"
    nhelp = "Minimum length a hit must be in order to be considered"
    phelp = "Minimum percent identity a hit must be in order to be considered"
    ohelp = "Output name [optional]"

    parser.add_argument("-b", "--blast",   required=True, type=str, help=bhelp)
    parser.add_argument("-m", "--mt",      required=True, type=str, help=rhelp)
    parser.add_argument("-a", "--ann",     required=True, type=str, help=ahelp)
    parser.add_argument("-o", "--out",     type=str,      help=ohelp, default=outName)
    parser.add_argument("-d", "--dist",    type=int,      help=mhelp, default=max_dist)
    parser.add_argument("-p", "--percent", type=float,    help=phelp, default=min_percent)
    parser.add_argument("-n", "--length",  type=int,      help=nhelp, default=min_bp)

    args = parser.parse_args()
    blast_file  = args.blast
    mt_id       = args.mt
    ann_file    = args.ann
    outName     = args.out
    max_dist    = args.dist
    min_percent = args.percent
    min_bp      = args.length

    assert os.path.isfile(blast_file), f"Could not locate {blast_file}"
    assert os.path.isfile(ann_file), f"Could not locate {ann_file}"
    assert max_dist > 0, f"--dist must be >= 1"
    assert (1.0 >= min_percent >= 0.0), f"--percent must be between 0 and 1.0"
    assert min_bp > 0, "--length must be >= 1"

    return 0

def file_opener(infile: str) -> TextIO:
    """helper func() to open file based on name extension"""
    return gzip.open(infile, "rt") if infile.endswith(".gz") else open(infile, 'r')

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

def set_mt_neighborhood() -> int:
    """grab the transcripts ids for the target genes"""

    global mt_id, ann_file

    # now to loop through and parse the annotation
    fh       = file_opener(ann_file)
    mt_genes = list()
    target   = mt_id + '\t'

    for line in fh:
        lineNum += 1
        if (len(line) == 0 or line[0] == '#' or line[0] == '\n'):
            continue

        if (line.startswith(target) == False):
            continue
        fields = line.split('\t')
        feat   = fields[2].lower()

        if (feat == "gene"):
            gene_id = get_gene_id(fields[8])
            start   = int(fields[3])
            end     = int(fields[4])
            if (start > end):
                start, end = end, start
            mt_genes.append((gene_id, start, end))
            
    fh.close()

    if (len(mt_genes) == 0):
        sys.exit(f"No gene records found in {os.path.basename(ann_file)} for sequence ID: {mt_id}")

    # fill in the neighborhood
    global mt_neigborhood
    mt_genes.sort(key=lambda x: (x[1], x[2]))

    for i in range(len(mt_genes)):
        mt_neigborhood[mt_genes[i][0]] = i

    return 0

def merge_hits(hit_map: dict[str, list[Hit]]) -> int:
    """merge the hits into one big hit depending on distance or neighorhood"""

    global max_dist, mt_neigborhood

    # first, sort the hits
    for hits in hit_map.values():
        hits.sort(key= lambda hit: (hit.start, hit.end))

    # next cluster
    new_map = defaultdict(list)

    for subj, hits in hit_map.items():
        if (len(hits) == 1):
            new_map[subj].append(hits.pop())
            continue
        # add the first hit to start the chain
        new_map[subj].append(hits[0])
        for i in range(1, len(hits)):
            prev = new_map[subj][-1]
            nxt  = hits[i]
            
    

def parse_blast() -> int:
    """parse the blast output file to load the hits"""

    global blast_file, min_bp, min_percent

    fh      = file_opener(blast_file)
    hit_map = defaultdict(list) # subject -> list[Hit]

    for line in fh:
        if (len(line) == 0 or line[0] == '#' or line[0] == '\n'):
            continue
        fields  = line.split('\t')
        assert len(fields) == 12, f"Error: Expected 12 columns in blast file. Offending line: {line}"
        hit_len = int(fields[3])
        hit_per = float(fields[2])
        if (hit_len < min_bp or hit_per < min_percent):
            continue
        query  = fields[0]
        subj   = fields[1]
        qstart = int(fields[6])
        qend   = int(fields[7])
        sstart = int(fields[8])
        send   = int(fields[9])

        if (qstart > qend):
            qstart, qend = qend, qstart
        if (sstart > send):
            sstart, send = send, sstart
        hit_map[subj].append(Hit(query, qstart, qend, sstart, send))

    fh.close()

    if (len(hit_map) == 0):
        sys.exit(f"Error: No blast records obtained from {blast_file}")

    # merge the hits
    merge_hits(hit_map)


def main() -> int:
    """entry point to this helper script"""    

    # retrieve the arguments
    get_arguments()

    # parse the annotation for the gene neighborhood
    set_mt_neighborhood()

    return 0
        
if __name__ == '__main__':
    main()
