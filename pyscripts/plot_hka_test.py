#!/bin/env python3

import argparse
import os
import gzip
import sys
import matplotlib.pyplot as plt
from collections import defaultdict


class Gene:
    __slots__ = ("id", "name", "seg", "div", "dir", "sig")

    #
    # id   = gene_id
    # name = gene symbol
    # seg  = number of segregating sites
    # div  = average divergence
    # dir  = direction (excess vs deficit)
    # sig  = significant after BF correction
    #
    def __init__(self, id_: str, name: str, seg: int, div: float, dir_ : str, sig: bool) -> None:
        self.id   = id_
        self.name = name
        self.seg  = seg
        self.div  = div
        self.dir  = dir_
        self.sig  = sig

input_file  = ''
populations = defaultdict(list)

def get_arguments() -> int:
    """function to get the users input"""

    global input

    # help messages & description
    desc  = "Plot the Polymorphism/Divergence results obtained from calc_gac_hka"
    ihelp = "<filename>.hka.tsv file generated from calc_gac_hka"

    parser = argparse.ArgumentParser(description=desc)
    parser.add_argument("-i", "--input", required=True,  type=str, help=ihelp)
    args = parser.parse_args()

    assert os.path.isfile(args.input),f"Could not locate {args.input}"

    input = args.input

    return 0

def parse_input() -> 0:
    """parse the input file and populate the populations map"""

    global populations

    fh = gzip.open(input_file, "rt") if input_file.endswith(".gz") else open(input_file, 'r')


    # 0  #population
    # 1  gene_id
    # 2  gene_name
    # 3  chrom
    # 4  start
    # 5  end
    # 6  region_bp
    # 7  called_sites
    # 8  low_n_sites
    # 9  outgroup_missing_sites
    # 10  outgroup_varies_sites
    # 11  S
    # 12  E_S
    # 13  D
    # 14  E_D
    # 15  S_over_E_S
    # 16  X2
    # 17  p
    # 18  q
    # 19  direction
    # 20  pop_specific
    # 21  status


    for line in fh:
        if (len(line) == 0 or line[0] == '#' or line[0] == '\n'):
            continue
        if (line.endswith("tested\n") == False):
            continue
        parts = line.split('\t')
        assert len(parts) == 22, f"Malformed line found in {input_file}: \n{line}"
        pop = parts[0]
        gid = parts[1]
        gnm = parts[2]
        seg = int(parts[11])
        div = float(parts[13])
        rec = parts[19]
        sig = float(parts[18]) < 0.05
        populations[pop].append(Gene(gid, gnm, seg, div, rec, sig))

    fh.close()

    if (len(pop) == 0):
        msg = f"No tested records in {input_file}"
        sys.exit(msg)

    return 0

def plot_hka() -> int:
    """plot each population into a seperate png"""

    global populations

    return 0

def main() -> int:
    """entry point to this application"""

    # get the input file
    get_arguments()

    # load the file
    parse_input()

    # plot
    plot_hka()

    return 0

if __name__ == "__main__":
    main()
