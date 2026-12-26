#!/usr/bin/env python3

import argparse
import sys
import os
import gzip
from typing import TextIO

fasta   = ''
outAA   = ''
outCDS  = ''
records = list()
passed  = list() # (name, aa, cds) triples that survived processing
skipped = list() # (name, reason) pairs
 
#
# the standard genetic code; '*' marks a stop codon
#
CODONS = {
    "TTT":'F', "TTC":'F', "TTA":'L', "TTG":'L',
    "CTT":'L', "CTC":'L', "CTA":'L', "CTG":'L',
    "ATT":'I', "ATC":'I', "ATA":'I', "ATG":'M',
    "GTT":'V', "GTC":'V', "GTA":'V', "GTG":'V',
    "TCT":'S', "TCC":'S', "TCA":'S', "TCG":'S',
    "CCT":'P', "CCC":'P', "CCA":'P', "CCG":'P',
    "ACT":'T', "ACC":'T', "ACA":'T', "ACG":'T',
    "GCT":'A', "GCC":'A', "GCA":'A', "GCG":'A',
    "TAT":'Y', "TAC":'Y', "TAA":'*', "TAG":'*',
    "CAT":'H', "CAC":'H', "CAA":'Q', "CAG":'Q',
    "AAT":'N', "AAC":'N', "AAA":'K', "AAG":'K',
    "GAT":'D', "GAC":'D', "GAA":'E', "GAG":'E',
    "TGT":'C', "TGC":'C', "TGA":'*', "TGG":'W',
    "CGT":'R', "CGC":'R', "CGA":'R', "CGG":'R',
    "AGT":'S', "AGC":'S', "AGA":'R', "AGG":'R',
    "GGT":'G', "GGC":'G', "GGA":'G', "GGG":'G',
}

class Seq:
    __slots__ = ("header", "seq")
    def __init__(self, header: str, seq: str) -> None:
        self.header = header
        self.seq    = seq

    def __len__(self) -> int:
        return len(self.seq)


def get_arguments() -> int:
    """grab the single input file"""

    global fasta, outAA, outCDS
    
    desc   = "Helper script to create a fasta file for a new amino and cds file using an initial cds file"
    parser = argparse.ArgumentParser(description=desc)

    # help messages & description
    fhelp = "Fasta file of CDS sequences [requierd]"
    ahelp = "Output amino acid fasta [default: <input>.pep.fa]"
    chelp = "Output CDS fasta [default: <input>.cds.fa]"

    parser.add_argument("-f", "--fasta",   help=fhelp, required=True, type=str)
    parser.add_argument("-a", "--out-aa",  help=ahelp, type=str, default='')
    parser.add_argument("-c", "--out-cds", help=chelp, type=str, default='')

    args   = parser.parse_args()
    fasta  = args.fasta
    outAA  = args.out_aa
    outCDS = args.out_cds

    assert os.path.isfile(fasta), f"Could not locate {fasta}"


    # create output files
    if (outCDS == '' or outAA == ''):

        #
        # strip a .gz and then the fasta suffix to build the default names
        #
        bname = os.path.basename(fasta)
        if (bname.endswith(".gz")):
            bname = bname[:-3]
        bname, _ = os.path.splitext(bname)

        if (outAA == ''):
            outAA = f"{bname}.pep.fa"
        if (outCDS == ''):
            outCDS = f"{bname}.cds.fa"

    return 0

def open_file(infile: str) -> TextIO:
    """helper function to create an input stream"""
    return gzip.open(infile, "rt") if infile.endswith(".gz") else open(infile, 'r')

def get_seq_id(header: str) -> str:
    """return the first characters before any spacing"""

    id_ = ''
    idx = header.find(' ')

    if (idx == -1):
        id_ = header[1:]
    else:
        id_ = header[1:idx]

    return id_

def load_records() -> int:
    """grab the transcripts from the fasta file for the target genes"""

    global fasta, records


    # parse and process:
    fh      = open_file(fasta)
    lineNum = 0
    curHdr  = '' # preserve the header
    curSeq  = list()

    for line in fh:

        lineNum += 1
        if (len(line) == 0 or line[0] == '#' or line[0] == '\n'):
            continue
        
        line = line.strip()

        if (len(line) == 0):
            continue

        if (line[0] == '>'):
            if (curHdr == ''):
                curHdr = get_seq_id(line)
            else:
                seq = ''.join(curSeq)
                records.append(Seq(curHdr, seq))
                # update
                curSeq.clear()
                seq   = ''
                curHdr = get_seq_id(line)
        elif (curHdr != ''):
            curSeq.append(line)

    fh.close()

    # get last bit
    if (len(curSeq) > 0):
        seq = ''.join(curSeq)
        records.append(Seq(curHdr, seq))

    if (len(records) == 0):
        sys.exit(f"Error: No fasta records load in {os.path.basename(fasta)}")

    print(f"Loaded {len(records)} fasta records")

    return 0

def process_seq(seq: str) -> tuple[str, str]:
    """return a pair with the AA and processed CDS entry for this sequence"""

    global CODONS

    aa  = ''
    cds = ''

    #
    # a codon alignment needs whole codons
    #
    if (len(seq) == 0 or len(seq) % 3 != 0):
        return (aa, cds)

    peptides  = list()
    upper_cds = list()

    for i in range(0, len(seq), 3):
        codon = seq[i:i + 3].upper()
        upper_cds.append(codon)
        peptides.append(CODONS.get(codon, 'X')) # default to unknown

    #
    # drop a terminal stop so the peptide and the cds agree;
    # pal2nal accepts a cds that is 3*aa or 3*aa + 3 long
    #
    if (peptides[-1] == '*'):
        peptides.pop()
        upper_cds.pop()
 
    #
    # a stop anywhere else means the frame or the annotation is wrong
    #
    if ('*' in peptides):
        return (aa, cds)
 
    aa  = ''.join(peptides)
    cds = ''.join(upper_cds)    

    return (aa, cds)

def reason_for(seq: str) -> str:
    """explain why process_seq rejected this sequence"""
 
    global CODONS
 
    if (len(seq) == 0):
        return "empty sequence"
 
    if (len(seq) % 3 != 0):
        return f"length {len(seq)} is not a multiple of 3"
 
    peptide = [CODONS.get(seq[i:i + 3], 'X') for i in range(0, len(seq), 3)]
 
    if (peptide[-1] == '*'):
        peptide.pop()
 
    count = peptide.count('*')
 
    if (count > 0):
        return f"{count} internal stop codon(s)"
 
    return "unknown"

def process_records() -> int:
    """process and write the new sequences"""

    global records

    for rec in records:
 
        aa, cds = process_seq(rec.seq)
 
        if (aa == '' or cds == ''):
            skipped.append((rec.header, reason_for(rec.seq)))
            continue
 
        passed.append((rec.header, aa, cds))
 
    if (len(passed) == 0):
        for name, reason in skipped:
            print(f"  skipped {name}: {reason}", file=sys.stderr)
        sys.exit(f"Error: No usable records in {os.path.basename(fasta)}")

    return 0

def write_fasta(outfile: str, index: int) -> int:
    """write one of the two outputs; index 1 is the AA, index 2 the CDS"""
 
    global passed
 
    fh = open(outfile, 'w')
 
    for entry in passed:
        name = entry[0]
        seq  = entry[index]
        fh.write(f">{name}\n")
        for i in range(0, len(seq), 60):
            fh.write(seq[i:i + 60] + "\n")
 
    fh.close()
 
    return 0
 
def write_records() -> int:
    """write the amino acid and the matched cds files"""
 
    global outAA, outCDS, passed, skipped
 
    write_fasta(outAA,  1)
    write_fasta(outCDS, 2)
 
    print(f"Wrote {len(passed)} records to {outAA} and {outCDS}")
 
    for name, reason in skipped:
        print(f"  skipped {name}: {reason}", file=sys.stderr)
 
    if (len(skipped) > 0):
        print(f"Skipped {len(skipped)} records", file=sys.stderr)
 
    return 0
        

def main() -> int:
    """entry point to this helper script"""    

    # retrieve the arguments
    get_arguments()

    # load the sequence records
    load_records()

    # now process each record
    process_records()

    # now write the records
    write_records()

    return 0
        
if __name__ == '__main__':
    main()
