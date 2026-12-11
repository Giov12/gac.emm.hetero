#!/usr/bin/env python3

import argparse
import sys
import os
import gzip
import textwrap

vcf_file    = ''
ref_fasta   = ''
ann_file    = ''
target      = ''
GENE        = None

# create once
_DNA_COMPLEMENT = str.maketrans("ATCGatcgNn", "TAGCtagcNn")

class Transcript:

    __slots__ = ("id", "exons", "stop_codon")

    def __init__(self, id_: str) -> None:
        self.id         = id_
        self.exons      = list()
        self.stop_codon = [-1, -1]

    def add_exons(self, start: int, end: int) -> None:
        self.exons.append((start - 1, end)) # set the indices to be 0-based

    def get_exons(self) -> list[tuple[int, int]]:
        self.exons.sort(key = lambda x: x[0])
        return self.exons

class Gene:

    __slots__ = ("id", "chr", "transcripts", "strand")

    def __init__(self, id_: str, chrom: str, strand: str) -> None:
        self.id          = id_
        self.chr         = chrom
        self.transcripts = list()
        self.strand      = strand

    
    def add_transcript(self, transcript_id: str, start: int, end: int) -> int:
        for i in range(len(self.transcripts)):
            if (self.transcripts[i].id == transcript_id):
                self.transcripts[i].add_exons(start, end)
                return 0
            
        #
        # if not executed, add the transcript
        #
        transcript = Transcript(transcript_id)
        transcript.add_exons(start, end)
        self.transcripts.append(transcript)
        return 0

    def add_stop_codon(self, transcript_id: str, start: int, end: int) -> int:
        for i in range(len(self.transcripts)):
            if (self.transcripts[i].id == transcript_id):
                self.transcripts[i].stop_codon = [start, end]
                return 0
        return 1
    
    def get_transcripts(self) -> list[Transcript]:
        return self.transcripts

    def has_transcripts(self) -> bool:
        return len(self.transcripts) > 0
    
class Sample:
    __slots__ = ("idx", "hap1", "hap2")
    def __init__(self) -> None:
        self.idx  = 0 # index in vcf header
        self.hap1 = list() # list of each nucleotide to ''.join() 
        self.hap2 = list() # list of each nucleotide to ''.join() 


def get_arguments() -> int:
    """grab the input files & optional output file name"""

    global vcf_file, ann_file, target, ref_fasta
    
    desc   = "Generate an Amino Acid sequence for each haplotype based on a target gene & phased vcf"
    parser = argparse.ArgumentParser(description=desc)

    # help messages & description
    thelp = "Target gene_id"
    ahelp = "Annotation file in GFF3/GTF format"
    rhelp = "Reference genome in fasta format to fill in missing genotypes [Optional]"
    vhelp = "Phased vcf file"

    parser.add_argument("-t", "--target", required=True, type=str, help=thelp)
    parser.add_argument("-r", "--ref",    required=True, type=str, help=rhelp)
    parser.add_argument("-a", "--ann",    required=True, type=str, help=ahelp)
    parser.add_argument("-v", "--vcf",    required=True, type=str, help=vhelp)

    args      = parser.parse_args()
    target    = args.targets
    ref_fasta = args.ref
    ann_file  = args.ann
    vcf_file  = args.vcf

    assert os.path.isfile(ann_file), f"Could not locate {ann_file}"
    assert os.path.isfile(vcf_file), f"Could not locate {vcf_file}"

    if (ref_fasta != ''):
        assert os.path.isfile(ref_fasta), f"Could not locate {ref_fasta}"

    return 0

def open_file(infile: str) -> TextIO:
    """helper function to create an input stream"""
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

def get_target() -> int:
    """grab the transcripts ids for the target genes"""

    global target, ann_file, GENE

    # now to loop through and parse the annotation
    fh   = open_file(ann_file)

    for line in fh:
        if (len(line) == 0 or line[0] == '#' or line[0] == '\n'):
            continue

        fields = line.split('\t')
        feat   = fields[2].lower()

        if (feat == "gene"):
            gene_id = get_gene_id(fields[8])
            if (gene_id == ''):
                msg = f"Failed to find a gene_id/ID in {ann_file}:\n{line}"
                sys.exit(msg)
            if (gene_id == target):
                GENE = Gene(gene_id, fields[0], fields[6])
            continue

        elif (feat != "cds" or feat != "stop_codon"):
            continue

        attrbMap = make_attrb_map(fields[8])

        if ("gene_id" not in attrbMap):
            if ("ID" not in attrbMap):
                msg = f"Failed to find a gene_id/ID in {ann_file}:\n{line}"
                sys.exit(msg)
            else:
                gene_id = attrbMap["ID"]
        else:
            gene_id = attrbMap["gene_id"]

        if (gene_id != target):
            continue
        if (GENE == None):
            msg = f"ERROR: CDS or stop_codon lines come before gene record line for target:\n{line}"
        
        start   = int(fields[3])
        end     = int(fields[4])
        tran_id = ''
        if ("transcript_id" in attrbMap):
            tran_id = attrbMap["transcript_id"]
            if ("transcript_version" in attrbMap):
                tran_vs = attrbMap["transcript_version"]
                tran_id = tran_id + '.' + tran_vs
        if (tran_id == ''):
            msg = f"Failed to find a transcript ID in {ann_file}:\n{line}"
            sys.exit(msg)
        if (feat == "cds"):
            Gene.add_transcript(tran_id, start, end)
        else:
            n = Gene.add_stop_codon(tran_id, start, end)
            if (n == 1):
                msg = "Error: stop_codon found before any CDS records for target"
                sys.exit(msg)
    fh.close()

    if (GENE == None):
        msg = f"Unable to locate gene_id {target} in {ann_file}"
        sys.exit(msg)
    elif (GENE.has_transcripts() == False):
        msg = f"Unable to find an CDS records for {target} in {ann_file}"
        sys.exit(msg)

    return 0

def get_header_id(header: str) -> str:
    """return the first characters before any spacing"""

    id_ = ''
    idx = header.find(' ')

    if (idx == -1):
        id_ = header[1:]
    else:
        id_ = header[1:idx]

    return id_

def reverse_transcribe(seq: str) -> str:
    """reverse transcribe a sequence"""

    return seq.translate(_DNA_COMPLEMENT)[::-1]

def make_sequences() -> int:
    """extract the exonic sequences"""

    global chroms, ref_fasta, outName, genes

    # parse and process
    fh      = gzip.open(ref_fasta, "rt") if ref_fasta.endswith(".gz") else open(ref_fasta, 'r')
    outfh   = gzip.open(outName, "wt") if outName.endswith(".gz") else open(outName, 'w')
    lineNum = 0
    curRec  = ''
    curSeq  = list()
    count   = 0

    for line in fh:

        lineNum += 1

        if (len(line) == 0 or line[0] == '#'):
            continue
        line = line.strip()

        if (line[0] == '>'):
            if (curRec == ''):
                curRec = get_header_id(line)
                if (curRec not in chroms):
                    curRec = ''
            else:
                seq = ''.join(curSeq)
                for gene_id, gene in genes.items():
                    if (gene.chr != curRec):
                        continue
                    transcripts = gene.get_transcripts()
                    for transcript in transcripts:
                        header = '>' + gene_id + '_' + transcript.id + '\n'
                        exons  = transcript.get_exons()
                        eseq   = list()
                        # exons are tuples of start:end positions
                        for exon in exons:
                            ex = seq[exon[0]:exon[1]]
                            eseq.append(ex)
                        Eseq = ''.join(eseq)
                        if (gene.strand == '-'):
                            Eseq = reverse_transcribe(Eseq)
                        Eseq  = textwrap.fill(Eseq, width=60) + '\n'
                        outfh.write(header)
                        outfh.write(Eseq)
                        count += 1

                # update
                curSeq.clear()
                seq    = ''
                curRec = get_header_id(line)
                if (curRec not in chroms):
                    curRec = ''

        elif (curRec != ''):
            curSeq.append(line)

    fh.close()

    if (curRec != ''):
        seq = ''.join(curSeq)
        for gene_id, gene in genes.items():
            if (gene.chr != curRec):
                continue
            transcripts = gene.get_transcripts()
            for transcript in transcripts:
                header = '>' + gene_id + '_' + transcript.id + '\n'
                exons  = transcript.get_exons()
                eseq   = list()
                # exons are tuples of start:end positions
                for exon in exons:
                    ex = seq[exon[0]:exon[1]]
                    eseq.append(ex)
                Eseq = ''.join(eseq)
                if (gene.strand == '-'):
                    Eseq = reverse_transcribe(Eseq)
                Eseq  = textwrap.fill(Eseq, width=60) + '\n'
                outfh.write(header)
                outfh.write(Eseq)
                count += 1

    outfh.close()

    return 0

def main() -> int:
    """entry point to this helper script"""    

    # retrieve the arguments
    get_arguments()

    # load the target
    get_target()

    # parse the vcf

    # parse the reference genome 
    make_sequences()
    
    return 0
        
if __name__ == '__main__':
    main()
