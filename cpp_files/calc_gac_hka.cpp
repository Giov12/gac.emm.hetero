#include <iostream>
#include <fstream>
#include <sys/stat.h>
#include <string>
#include <vector>
#include <zlib.h>
#include <iomanip>
#include <algorithm>
#include <unordered_map>
#include <unordered_set>
#include <random>
#include <cmath>
#include <cstdlib>
#include <climits>
#include <Sequence/HKA.hpp>

using std::string;
using std::fstream;
using std::ifstream;
using std::ofstream;
using std::vector;
using std::cerr;
using std::cout;
using std::stoi;
using std::sort;
using std::unordered_map;
using std::unordered_set;
using std::setprecision;
using std::mt19937_64;
using std::uniform_int_distribution;
using std::make_move_iterator;


//
// Per-gene HKA test (Hudson, Kreitman & Aguade 1987) for each of the three
// stickleback populations (Paulina, Barabara, Bear Paw), each tested individually
// against the same outgroup species
//
// the methods that are actually performing the calculation (i.e, the HKA test)
// are provided by the libsequence tool
//
// Thornton, K. (2003). Libsequence: a C++ class library for evolutionary genetic analysis.
// Bioinformatics, 19(17), 2325-2327.
//
// for Watterson A calculation, cite
// Watterson, G. A. (1975). On the number of segregating sites in genetical models without 
// recombination. Theoretical population biology, 7(2), 256-276.
//

typedef unsigned int uint;
typedef unsigned long ulong;

//
// global constants for this analysis
//
const string BP_PREFIX       = "Bear_Paw"; // sample ids starting with this are bear paw
const string PAULINA_PREFIX  = "Paulina";  // sample ids starting with this are Paulina
const string BARABARA_PREFIX = "Barabara"; // sample ids starting with this are Barabara
const string MT              = "MT";       // haploid for all, so skip
const string Y               = "Y";        // haploid for males, missing in females, so skip
const string X               = "XIX";      // haploid for males 2.5 Mb and onwards
const uint   PAR_END         = 2500000;    // end of the pseudoautosomal region on X


enum Sex {
    Male   = 0,
    Female = 1
};

enum Pop {
    PAULINA  = 0,
    BARABARA = 1,
    BEAR_PAW = 2,
    NPOPS    = 3
};

struct Exon {
    uint start;
    uint end;
};

struct Attribute {
    string key;
    string val;
};

// HKA output for 1 candidate gene per population
struct Result {
  bool   tested = false;
  string status = "not_tested";  
  double E_S    = 0.0;
  double E_D    = 0.0;
  double ratio  = 0.0; // S / E_S
  double X2     = 0.0;
  double p      = 1.0;
  double q      = 1.0;
  bool pop_specific = false;

};

struct PopCounts {
    //
    // per population tallies for one gene (or the background)
    //
    uint   called = 0;   // sites usable in this population (enough alleles & outgroup called)
    uint   S      = 0;   // segregating sites among the n drawn alleles
    double D      = 0.0; // summed per-site divergence from the outgroup
    uint   low_n  = 0;   // sites skipped: fewer than n called alleles
};

// singleton struct for logging some of the parsing stats
struct VcfStats {
    uint  records           = 0;
    uint  no_gene_chrom     = 0; // chromosome without tested genes (incl. XIX, Y, MT)
    uint  outside           = 0; // not in any gene region
    uint  filtered          = 0; // FILTER not PASS / '.'
    uint  not_snp           = 0; // indel, '*', N or other non-SNP allele
    uint  og_missing        = 0; // outgroup not called
    uint  og_varies         = 0; // outgroup heterozygous or samples disagree
    uint  haploid_calls     = 0; // single-allele GTs, treated as missing
    uint  low_n[Pop::NPOPS] = {0, 0, 0};
    uint  used[Pop::NPOPS]  = {0, 0, 0};
};

class Sample {
private:
    Sex  _sex;
    bool _ogrp; // outgroup
    bool _in_vcf = false;
public:
    string id;
    Pop   pop;
    
    Sample(string &id, Sex s, Pop &p, bool ogrp){
        this->id     = id;
        this->pop    = p;
        this->_sex   = s;
        this->_ogrp  = ogrp;
    }

    ~Sample(){}

    Sex sex(void) const {
        return this->_sex;
    }

    void mark_present(void){
        this->_in_vcf = true;
    }

    bool in_vcf(void) const {
        return this->_in_vcf;
    }

    bool is_outgroup(void){
        return this->_ogrp;
    }
};

class Gene {
private:
    bool _coding       = false;
    bool _mitocarta    = false;
    uint _length       = 0;
    vector<Exon> _exons;

    void _resolve_exons(void){
        //
        // de-duplicate & merge overlapping exons
        //

        // handles empty
        if (this->_exons.empty()){
            return;
        }

        vector<Exon> _resolved;

        const int _count = this->_exons.size();
        _resolved.reserve(_count);

        //
        // sort to then just go exon by exon
        //
        sort(this->_exons.begin(), this->_exons.end(), []
            (const Exon &exon1, const Exon &exon2){
                if (exon1.start == exon2.start){
                    return exon1.end < exon2.end;
                }
                return exon1.start < exon2.start;
            }
        );

        _resolved.push_back(this->_exons.front());
        int i = 1;

        while (i < _count){
            Exon &prev = _resolved.back();
            Exon &next = this->_exons[i];

            // is there overlap?
            if (next.start <= prev.end){
                if (next.end > prev.end){ // merge if true
                    prev.end = next.end;
                }
            }
            else {
                _resolved.push_back(next);
            }
            i++;
        }
        this->_exons = _resolved;
    }

public:
    string       id;
    string       name;
    string       chrom;
    uint         start;
    uint         end;
    vector<Exon> regions;

    Gene (string id_, string name, string chrom, uint start, uint end){
        this->id    = id_;
        this->name  = name;
        this->chrom = chrom;
        this->start = start;
        this->end   = end;
    };

    ~Gene(){
        this->_exons.clear();
        this->regions.clear();
    }

    void add_exon(Exon exon){
        //
        // just add the exon for now
        // & then we will resolve
        // the exons at the end
        //

        this->_exons.push_back(exon);
    }

    void resolve_regions(const bool include_introns){
        //
        // with introns, the region is the entire gene (exonic + intronic sites)
        // otherwise it is the merged exons
        //
        this->_resolve_exons();

        if (include_introns){
            this->regions.push_back({this->start, this->end});
            this->_exons.clear();
        }
        else {
            this->regions.insert(regions.end(), make_move_iterator(this->_exons.begin()), 
                                                make_move_iterator(this->_exons.end()));
        }

        for (uint i = 0; i < this->regions.size(); i++){
            this->_length += this->regions[i].end - this->regions[i].start + 1;
        }
    }

    bool in_region(uint pos) const {
        //
        // regions are sorted & do not overlap,
        // so stop once one starts past pos
        //
        for (uint i = 0; i < this->regions.size(); i++){
            const Exon &r = this->regions[i];
            if (r.start > pos){
                return false;
            }
            if (pos <= r.end){
                return true;
            }
        }
        return false;
    }

    uint length(void) const {
        return this->_length;
    }

    void set_as_coding(void){
        this->_coding = true;
    }

    void tag(void){
        this->_mitocarta = true;
    }

    bool is_mitocarta(void){
        return this->_mitocarta;
    }

    bool is_coding(void) const {
        return this->_coding;
    }
 
};

class Chrom {

public:
    vector<Gene*> genes;
    vector<uint> ends;

    Chrom(void){};
    ~Chrom(){
        this->genes.clear();
        this->ends.clear();
    }

    void purge(void){
        for (int i = 0; i < this->genes.size(); i++){
            delete this->genes[i];
        }
    }
};

bool
file_exists(const string &path){
    struct stat buffer;
    return stat(path.c_str(), &buffer) == 0;
}

bool
is_compressed(const string &path){
    if (path.size() < 4){
        return false; // checking for .gz extension
    }
    uint idx = path.size() - 1;
    return path[idx - 2] == '.' && path[idx - 1] == 'g' && path[idx] == 'z'; 
}

void 
open_in_filestream(bool gzipped, gzFile &gz_fh, ifstream &fh, const string &infile){

    bool bad;
    if (gzipped){
        gz_fh = gzopen(infile.c_str(), "rb");
        bad   = gz_fh == NULL;
    }
    else {
        fh.open(infile);
        bad = !fh.is_open();
    }

    if (bad){
        cerr << "Error: could not open " << infile << '\n';
        exit(1);    
    }
}

void 
close_in_filestream(bool gzipped, gzFile &gz_fh, ifstream &fh){
    if (gzipped){
        gzclose(gz_fh);
    }
    else {
        fh.close();
    }
}

string
get_gzline(gzFile fh, bool &eof){
    //
    // construct a string that reaches the '\n' character
    //
    string line;
    const int buff_size = 8192;
    char buffer[buff_size];
    bool chars_read = false; // were characters read

    while (true){
        char *read_chars = gzgets(fh, buffer, buff_size);

        if (read_chars == NULL){
            break; // reach the end of the file stream
        }
        chars_read = true;
        line      += buffer;
        if (!line.empty() && line.back() == '\n'){
            break;
        }
    }

    eof = !chars_read; // will be true if no characters read
    return line;
}

bool
read_line(bool gzipped, gzFile &gz_fh, ifstream &fh, string &line){
    //
    // return false at the end of the file
    // \n chars are removed
    //

    bool eof;
    if (gzipped){
        line = get_gzline(gz_fh, eof);
        if (eof){
            return false;
        }
    }
    else if (!getline(fh, line)){
        return false;
    }

    // we didn't return, so strip \n
    while (!line.empty() && (line.back() == '\n' || line.back() == '\r')){
        line.pop_back();
    }

    return true;
}


int
parse_tabular(string &line, vector<string> &parts){

    //
    // parse a '\t' delimited line
    //

    int start  = 0, end = 0;

    //
    // start from an empty vector
    //
    parts.clear();

    while (end < line.size()){
        if (line[end] == '\t'){
            parts.emplace_back(line.substr(start, end - start));
            start = end + 1;
        }
        end++;
    }

    if (start < line.size()){
        parts.emplace_back(line.substr(start));
    }

    return 0;
}

bool
starts_with(const string &str, const string &prefix){
    if (prefix.size() > str.size()){
        return false;
    }
    return str.compare(0, prefix.size(), prefix) == 0;
}

int
sample_population(const string &sample_id){
    //
    // the population is in the sample name,
    // anything else in the pop map is the outgroup
    //
    if (starts_with(sample_id, PAULINA_PREFIX)){
        return Pop::PAULINA;
    }
    if (starts_with(sample_id, BARABARA_PREFIX)){
        return Pop::BARABARA;
    }
    if (starts_with(sample_id, BP_PREFIX)){
        return Pop::BEAR_PAW;
    }
    return -1;
}

int
parse_popmap(const string &pop_file, vector<Sample*> &samples, unordered_map<string, uint> &sample_index){

    //
    // read in the tsv file that contains the population map that includes
    // an outgroup
    //

    ifstream fh(pop_file);

    if (!fh.is_open()){
        cerr << "Error: Unable to open " << pop_file << '\n';
        exit(EXIT_FAILURE);
    }

    string line, sample_id, pop;
    vector<string> parts;
    uint ogs = 0;
    char sex;

    while (getline(fh, line)){

        while (!line.empty() && line.back() == '\r'){
            line.pop_back();
        }

        if (line.empty()){
            continue;
        }

        parse_tabular(line, parts);

        if (parts.size() != 3){
            cerr << "Error: Invalid format in mapping file. Expected 3 columns."
                 << " Each row should be [sample][pop][sex]."
                 << " Offending line:\n" << line;

            exit(EXIT_FAILURE);
        }
        sample_id = parts[0];
        pop       = parts[1];
        sex       = parts[2][0];

        if (sex != 'M' && sex != 'F'){
            cerr << "Error: Found an invalid Sex entry. Expected M or F in column 3 in pop map."
                 << " Offending line:\n" << line;
            exit(EXIT_FAILURE);
        }

        int pop_id     = sample_population(sample_id);
        bool outgroup  = pop_id == -1;
        ogs           += outgroup ? 1 : 0; 

        Sex s = sex == 'M' ? Sex::Male : Sex::Female;
        Sample *sample = new Sample(sample_id, s, pop_id, outgroup);
        
        samples.push_back(sample);        
    }

    fh.close();

    if (samples.empty()){
        cerr << "No samples were found in the population map\n";
        exit(EXIT_FAILURE);
    }
    if (ogs != 1){
        cerr << "Error: Expected only 1 outgroup. Found " << ogs << '\n';
        exit(EXIT_FAILURE);
    }

    cerr << "Loaded " << samples.size() << " samples from " << pop_file << '\n';

    return 0;

};

void
parse_attributes(string &attributes, vector<Attribute> &atrbVec){

    //
    // get the gene_id from a ';' delimited string
    // if we only want the gene_id
    //

    if (attributes.empty()){
        return;
    }

    size_t start = 0, next = string::npos, length = attributes.size();
    string part;

    atrbVec.clear(); // ensure new entries

    // iterate over a ';' delimited string
    while (start <= length){
        next = attributes.find(';', start);
        part = next == string::npos ? attributes.substr(start) : attributes.substr(start, next - start);
        
        // strip whitespace
        uint i = 0;
        while (i < part.size() && part[i] == ' '){
            i++;
        }

       part = part.substr(i);

       if (!part.empty()){
            size_t idx = part.find(' '); // find if we have a key value pair
            if (idx != string::npos){
                string key   = part.substr(0, idx);
                string value = part.substr(idx + 1);
                // remove qoutes
                if (value.size() >= 2 && value[0] == '"' && value.back() == '"'){
                    value = value.substr(1, value.size() - 2);
                }
                atrbVec.push_back({key, value});
            }
       }
        // we reached the end
        if (next == string::npos){
            break;
        }
        start = next + 1;
    }
}

bool 
in_par(const Gene *gene){
    // checks if this gene overlaps or is contained int the PAR region in stickleback

    if (gene->chrom != X){
        return false;
    }

    return gene->start >= PAR_END || gene->end >= PAR_END;
}

int
parse_annotation(const string &ann, unordered_map<string, Chrom> &genome,
                 unordered_set<string> &target_genes, 
                 vector<string> &chrom_order, const bool include_introns){
    //
    // collect all protien-coding genes and tag the mitocarta genes
    //

    bool gzipped = is_compressed(ann);
    gzFile gz_fh = NULL;
    ifstream txt_fh;

    open_in_filestream(gzipped, gz_fh, txt_fh, ann);

    //
    // we will create a mapping
    // for gene_id -> Gene & at
    // the end, move them into 
    // the genome container
    //
    // chr -> gene_id -> Gene
    //
    unordered_map<string, unordered_map<string, Gene*>> gene_map;

    //
    // create the objects we need to store info
    //
    vector<string> parts;
    vector<Attribute> atrbVec;
    Gene *g;
    string line, chrom, gene_id, gene_name;
    uint start, end, tagged = 0;

    while (read_line(gzipped, gz_fh, txt_fh, line)){
        if (line.empty() || line[0] == '#' || line[0] == '\n'){
            continue;
        }

        parse_tabular(line, parts);
        if (parts.size() < 9){
            cerr << "Malformed line in " << ann << '\n' << line;
            exit(1);
        }

        chrom = parts[0];

        if (parts[2] == "gene" || parts[2] == "exon" || parts[2] == "CDS"){

            if (parts[8].back() == '\n'){
                parts[8].pop_back(); // strip new line char
            }
            // grab the gene_id for this gene
            parse_attributes(parts[8], atrbVec);
            gene_id.clear();
            gene_name.clear();
            for (uint i = 0; i < atrbVec.size(); i++){
                if (atrbVec[i].key == "gene_id"){
                    gene_id = atrbVec[i].val;
                }
                else if (atrbVec[i].key == "gene_name"){
                    gene_name = atrbVec[i].val;
                }
            }
            if (gene_id.empty()){
                cerr << "Unable to get gene_id for the following record:\n" << line;
                exit(1);
            }
            chrom = parts[0];
            start = (uint)stoi(parts[3]);
            end   = (uint)stoi(parts[4]);
            if (parts[2] == "gene"){
                g = new Gene(gene_id, gene_name, chrom, start, end);
                if (target_genes.count(gene_id) > 0){
                    g->tag();
                    tagged++;
                }
                gene_map[chrom][gene_id] = g;
            }
            else if (gene_map[chrom].find(gene_id) != gene_map[chrom].end()) {
                if (parts[2] == "exon"){
                    Exon exon{start, end};
                    gene_map[chrom][gene_id]->add_exon(exon);
                }
                else {
                    gene_map[chrom][gene_id]->set_as_coding();
                }
            }
            else {
                cerr << "Malformed annotations. Exon came before gene entry. "
                     << "Offending line:\n" << line;
                exit(1);
            }
        } // end of exon parsing
    } // end of parsing

    close_in_filestream(gzipped, gz_fh, txt_fh);

    if (gene_map.empty()){
        cerr << "No genes were found in " << ann << '\n';
        exit(1);
    }
    else if (tagged != target_genes.size()){
        cerr << "Error: Not every gene_id in the gene list was found in the annotation\n";
        exit(EXIT_FAILURE);
    }
    cerr << "Found all target mitocarta genes\n";

    // move the genes into the genome map
    uint total = 0, unplaced = 0;
    for (auto itr = gene_map.begin(); itr != gene_map.end(); itr++){
        chrom = itr->first;
    
        if (chrom == MT || chrom == Y){
            // check for mitocarta genes that will not be added
            unordered_map<string, Gene*> &genes = itr->second;
            for (auto jtr = genes.begin(); jtr != genes.end(); jtr++){
                unplaced += jtr->second->is_mitocarta() ? 1 : 0;
                delete jtr->second; // we won't be returning to this gene
            }
            continue;
        }
        unordered_map<string, Gene*> &genes = itr->second;
        vector<Gene*> &chrom_genes          = genome[chrom].genes;

        chrom_genes.reserve(genes.size()); // reserve enough space
        for (auto jtr = genes.begin(); jtr != genes.end(); jtr++){
            if (!jtr->second->is_coding() || in_par(jtr->second)){
                unplaced += jtr->second->is_mitocarta();
                continue; // skip non-coding genes
            }
            jtr->second->resolve_regions(include_introns); // collapse & merge exons
            chrom_genes.push_back(jtr->second);
            total++;
        }

        // now sort for downstream binary search
        sort(chrom_genes.begin(), chrom_genes.end(),[]
            (const Gene *geneA, const Gene *geneB){
                if (geneA->start == geneB->start){
                    return geneA->end < geneB->end;
                }
                return geneA->start < geneB->start;
            }
        );

        // precompute the gene ends for binary search
        uint furthest = 0;
        vector<uint> &ends = genome[chrom].ends;
        ends.resize(chrom_genes.size());

        for (uint n = 0; n < chrom_genes.size(); n++){
            furthest = furthest >= chrom_genes[n]->end ? furthest : chrom_genes[n]->end;
            ends[n]  = furthest;
        }
        chrom_order.push_back(chrom);
    }

    cerr << "Loaded " << total << " genes on autosomes\n";
    if (unplaced > 0){
        cerr << "Warning: " << unplaced << " mitocarta genes are on unplaced contigs, mitochondria, or the Y chromosome\n";
    }
    return 0;
}

int
load_target_genes(const string &genes_file, unordered_set<string> &targets){

    //
    // helper function to create a container holding the gene_ids of the Mitocarta orthologs
    //

    std::ifstream fh(genes_file);

    if (!fh.is_open()) {
        cerr << "Error: Could not open the file " << genes_file << '\n';
        exit(1);
    }

    string line;
    
    while (getline(fh, line)) {
        targets.insert(line);
    }

    fh.close();

    if (targets.empty()){
        cerr << "Error: No gene_ids were found in " << genes_file << '\n';
        exit(EXIT_FAILURE);
    }

    cerr << "Loaded " << targets.size() << " target genes\n";

    return 0;
}

int
is_hetero(string &geno){
    
    // return 1 if this is a heterozygous
    // genotype, else 0

    if (geno.empty()){
        cerr << "Error: Encountered a not a valid genotype call\n";
        exit(1);
    }

    string a1, a2;
    uint start = 0, end = 0, length = geno.size();

    while (end < length){
        if (geno[end] == '/' || geno[end] == '|'){
            if (a1.empty()){
                a1 = geno.substr(start, end - start);
            }
            start = end + 1;
        }
        end++;
    }

    a2 = geno.substr(start);

    return a1 == a2 ? 0 : 1;
}

int
find_genes(const uint pos, const Chrom *chrom, vector<Gene*> &hits, vector<bool> &exonic){
    //
    // collect every gene that has an overlap with pos &
    // whether pos is exonic in that gene
    //

    hits.clear();
    exonic.clear();

    if (chrom == nullptr || chrom->genes.empty()){
        return 1;
    }

    const uint ngenes = chrom->genes.size();

    //
    // first gene whose end reaches pos
    // every gene before it ends before pos
    //
    uint left = 0, right = ngenes, mid;
    while (left < right){
        mid = left + (right - left) / 2;
        if (chrom->ends[mid] >= pos){
            right = mid;
        }
        else {
            left = mid + 1;
        }
    }

    // genes are sorted by start, so stop once one starts past pos
    while (left < ngenes){
        Gene *gene = chrom->genes[left];
        if (gene->start > pos){
            break;
        }
        if (pos <= gene->end){
            hits.push_back(gene);
            exonic.push_back(gene->in_region(pos));
        }
        left++;
    }

    return 0;
}

void
set_field_bounds(const string &line, const vector<size_t> &tabs, uint p, size_t &start, size_t &end){
    
    //
    // helper function to set the start & end positions for subfield the pth entry
    //
    start = p == 0 ? 0 : tabs[p - 1] + 1;
    end   = p < tabs.size() ? tabs[p] : line.size();

}

int
parse_gt(const string &line, size_t start_pos, size_t end_pos, int &a1, int &a2){

    //
    // read the GT subfield of a sample column
    // returns:
    //  2  = diploid
    //  1  = haploid
    //  0  = missing
    //  -1 = unexpected/malformed
    //

    int alleles[2] = {-1 , -1};
    int nalleles   = 0;
    bool missing   = false;
    size_t i       = start_pos;

    while (i < end_pos && line[i] != ':'){
        if (nalleles == 2){
            return -1; // we ecountered >2 alleles? unexpected / bad
        }

        if (line[i] == '.'){
            missing = true;
            i++;
        }
        // compare the ascii vals
        else if (line[i] >= '0' && line[i] <= '9'){
            int val = 0;
            while (i < end_pos && line[i] >= '0' && line[i] <= '9'){
                // build the integer by shifting it by powers of ten
                val = val * 10 + (line[i] - '0');
                i++;
            }
            alleles[nalleles] = val;
        } 
        else {
            return -1;
        }
        nalleles++;

         // after an allele: a separator, ':' or the end of the column
        if (i < end_pos && line[i] != ':'){
            if (line[i] != '/' && line[i] != '|'){
                return -1;
            }
            i++;
            if (i >= end_pos || line[i] == ':'){
                return -1; // dangling separator
            }
        }
    } // end of while i

    if (nalleles == 0){
        return -1; // empty GT
    }
    if (missing){
        return 0;
    }

    // haploid
    a1 = alleles[0];
    if (nalleles == 1){
        a2 = a1;
        return 1;
    }

    // diploid
    a2 = alleles[1];
    return 2;

}

bool
parse_pos(const string &line, size_t start, size_t end, uint &pos){
    
    //
    // assign pos the integer at this record
    //

    if (start >= end){
        return false; // should not happen, truncated line
    }

    ulong val = 0;
    for (size_t i = start; i < end; i++){
        if (line[i] < '0' || line[i] > '9'){
            return false;
        }
        val = val * 10 + (line[i] - '0');
    } // end of i

    // either not set or does not fit in a nice 32-bit int
    if (val == 0 || val > 4294967295UL){
        return 0;
    }

    pos = (uint)val;

    return true;
}

bool
is_base(char c){
    // small helper func() to just ensure this is a valid nucleotide entry
    return c == 'A' || c == 'C' || c == 'G' || c == 'T' || c == 'N' ||
           c == 'a' || c == 'c' || c == 'g' || c == 't' || c == 'n';
}

double
watterson_a(const uint nalleles){
    //
    // compute the expected number of segregating sites per
    // unit theta 
    //

    double a = 0.0;

    for (uint n = 0; n < nalleles; n++){
        a += 1.0 / (double)n;
    }

    return a;
}

uint
is_segregating(const vector<int> &alleles, uint n, mt19937_64 &rng, vector<int> &pool){

    //
    // determine if this site is polymorphic among n alleles
    // 
    // To make genes comparable to one another, we will randomy downsample to n
    // alleles where alleles.size() is larger than n. Reasoning, the more alleles
    // you have at one gene may make a gene seem more polymorphic compare to another
    // when it is really a factor of sampling that is driving that difference
    //
    // 4 = max alleles, biallelic outgroup alleles + biallelic sites = 4 alleles
    //

    const uint     m = alleles.size();
    uint copies[4] = {0, 0, 0, 0};

    for (uint i = 0; i < m; i++){
        copies[alleles[i]]++;
    }

    uint largest = 0;
    for (uint i = 0; i < 4; i++){
        largest = largest < copies[i] ? copies[i] : largest;
    }

    if (largest == m){
        return 0; // monomorphic
    }
    if (largest < n){
        return 1; // not enough alleles
    }

    //
    // the first n alleles of the pool are the subsample
    //
    pool = alleles;
    for (uint i = 0; i < n; i++){
        uniform_int_distribution<uint> pick(i, m - 1);
        uint j  = pick(rng);
        int tmp = pool[i];
        pool[i] = pool[j];
        pool[j] = tmp;

        if (pool[i] != pool[0]){ // this is segregating
            return 1;
        }
    }


}

int
parse_vcf(const string &vcf, vector<Sample *> &samples, const unordered_map<string,uint> &sample_index,
          unordered_map<string, Chrom> &genome, const uint n_draw[Pop::NPOPS],
          mt19937_64 &rng, PopCounts background[Pop::NPOPS], VcfStats &stats){

    //
    // this function will collect all the sites & attach them to each gene for
    // testing
    //
    // background is a vector containing for each population, the genome-wide (i.e., background)
    // stands (polymorphism/divergence). n_draw is just the population-specific number of alleles
    // to pool from to account of missing data
    //

    bool gzipped = is_compressed(vcf);
    gzFile gz_fh = NULL;
    ifstream txt_fh;

    open_in_filestream(gzipped, gz_fh, txt_fh, vcf);
    const uint nsamples = samples.size();

    //
    // vectors will be used to count hets at each record
    // for each of the seperate categories
    //
    vector<uint> pop_cols[Pop::NPOPS]; // ingroup VCF columns per population
    vector<size_t> tabs;               // hold line indices for each tab to avoid allocating seperate strings
    vector<Gene*>  hits;               // all overlapping genes at pos

    string line, curChrom;
    uint   pos, ncol = 0;
    int    og_col = -1;
    bool   header = false, on_x = false;
    Chrom *chrom  = nullptr;
    vector<string> parts;

    // counters for logging to standard error
    ulong records = 0, used = 0, skip_chrom = 0, skip_indel = 0, skip_multi = 0;
    ulong haploid_calls = 0, male_x_calls = 0;

    while (read_line(gzipped, gz_fh, txt_fh, line)){

        if (line.empty() || line[0] == '\n'){
            continue;
        }

        if (line[0] == '#'){
            if (starts_with(line, "#CHROM")){
                if (line.back() == '\n'){
                    line.pop_back(); // we need to parse this file
                } 
                parse_tabular(line, parts);
                    if (parts.size() < 10){
                        // there is no genotype info here
                        cerr << "No sample information found in " << vcf << '\n';
                        exit(1);
                    }
                    // now parse through
                    ncol = parts.size();
                    uint unmapped = 0;
                    for (uint i = 9; i < ncol; i++){
                        auto itr = sample_index.find(parts[i]);
                        if (itr == sample_index.end()){
                            cerr << "Warning: VCF sample " << parts[i] << " is not int he popmap. Ignorning..\n";
                            unmapped++;
                            continue;
                        }
                        Sample *sample = samples[itr->second];
                        if (sample->is_outgroup()){
                            og_col = (int)ncol;
                        }
                        else {
                            pop_cols[sample->pop].push_back(i);
                        }
                        col_to_sample[i - 9] = itr->second;
                        samples[itr->second]->mark_present();
                }

                // now check that every sample is in the vcf
                for (uint s = 0; s < nsamples; s++){
                    if (!samples[s]->in_vcf()){
                        cerr << "Error: sample " << samples[s]->id << " not in vcf\n";
                        exit(EXIT_FAILURE);
                    }
                }

                if (og_col == -1){
                    cerr << "Error: Outgroup not found in vcf\n";
                    exit(EXIT_FAILURE);
                }

                header = true;
                cerr << "Matched " << nsamples << " VCF samples to the pop map";
                    if (unmapped > 0){
                        cerr << " (" << unmapped << " ignored)";
                    }
                    cerr << '\n';
            }
            continue;
        }

        if (!header){
            cerr << "Error: Could not find #CHROM header containg sample information\n";
            exit(1);
        }
        records++;

        //
        // are we switching chromosomes?
        //
        size_t first_tab = line.find('\t');
        if (first_tab == string::npos){
            cerr << "Error: Malformed VCF record:\n" << line << '\n';
            exit(EXIT_FAILURE);
        }

        if (line.compare(0, first_tab, curChrom) != 0){
            curChrom = line.substr(0, first_tab);
            chrom    = genome.count(curChrom) == 0 ? nullptr : &genome[curChrom];
            on_x     = curChrom == X;
        }

        if (chrom == nullptr || curChrom == MT || curChrom == Y){
            stats.no_gene_chrom++;
            continue;
        }


        // collect positions of each subfield
        tabs.clear();
        for (size_t i = 0; i < line.size(); i++){
            if (line[i] == '\t'){
                tabs.push_back(i);
            }
        }
        if (tabs.size() + 1 != ncol){
            cerr << "Error: Expected " << ncol << " columns but found " << tabs.size() + 1
                 << " at " << curChrom << '\n';
            exit(1);
        }

        // field starts & ends
        size_t fs, fe;

        set_field_bounds(line, tabs, 1, fs, fe);
        if (!parse_pos(line, fs, fe, pos)){
            cerr << "Error: Invalid POS on " << curChrom << ":\n" << line.substr(0, 200) << '\n';
            exit(1);
        }

        // check if this site falls past the PAR
        if (on_x && pos >= PAR_END){
            stats.haploid_calls++;
            continue;
        }

        //
        // REF must be a valid nuc. Alt must be '.' (invariant site) or one
        // base (biallelic SNP). Indels, '*' & other non-traditional nucs are skipped
        // so they don't count in the denominator
        //
        set_field_bounds(line, tabs, 3, fs, fe);
        if (fe - fs != 1 || !is_base(line[fs])){
            stats.not_snp++;
            continue;
        }

        // only process biallelic sites
        set_field_bounds(line, tabs, 4, fs, fe);
        uint nalt = 0;
        bool snp  = true;
        if (fe - fs == 1 && line[fs] == '.'){
            nalt = 0; // invariant site, every called fish is homozygous REF
        }
        else if ((fe - fs) % 2 == 0){
            snp = false; // single bases seperated by commas always have an odd length
        }
        else {
            for (size_t i = fs; i < fe; i++){
                if ((i - fs) % 2 == 0){
                    if (!is_base(line[i])){
                        snp = false;
                        break;
                    }
                    nalt++;
                }
                else if (line[i] != ','){
                    snp = false;
                    break;
                }
            } // end of size_t i
        }

        if (!snp || nalt >= 4){
            stats.not_snp++;
            break;
        }

        // GT must be the first FORMAT key
        set_field_bounds(line, tabs, 8, fs, fe);
        if (fe - fs < 2 || line[fs] != 'G' || line[fs + 1] != 'T' || (fe - fs > 2 && line[fs + 2] != ':')){
            cerr << "Error: GT is not the first FORMAT key at " << curChrom << ':' << pos << '\n';
            exit(1);
        }


    } // end of file parsing

    close_in_filestream(gzipped, gz_fh, txt_fh);

    if (!header){
        cerr << "Error: Could not find #CHROM header containing sample information\n";
        exit(1);
    }

    cerr << "Records read: " << records << '\n'
         << "  used (SNP or invariant on assembled chromosomes): " << used << '\n'
         << "  skipped, MT / Y / unplaced contig: " << skip_chrom << '\n'
         << "  skipped, indel / symbolic / spanning deletion: " << skip_indel << '\n'
         << "  skipped, multiallelic: " << skip_multi << '\n'
         << "Male genotypes ignored past the XIX PAR (" << PAR_END << "): " << male_x_calls << '\n';

    if (haploid_calls > 0){
        cerr << "Warning: " << haploid_calls << " haploid genotype calls were ignored\n";
    }

    return 0;
}


int
write_mean(ofstream &fh, double sum, ulong n){
    //
    // mean, or NA when nothing was counted
    //
    if (n == 0){
        fh << "NA";
    }
    else {
        fh << sum / (double)n;
    }

    return 0;
}

int
open_out(const string &path, ofstream &fh){
    
    //
    // helper func() to the 3 write functions below
    //
    
    fh.open(path);
    if (!fh.is_open()){
        cerr << "Error: Unable to write " << path << '\n';
        exit(1);
    }
    fh << setprecision(8);

    return 0;
}



int
clean_up(vector<Sample*> &samples, unordered_map<string, Chrom> &genome){
    // helper func() to free the mem to the pointers

    for (int i = 0; i < samples.size(); i++){
        delete samples[i];
    }

    for (auto itr = genome.begin(); itr != genome.end(); itr++){
        itr->second.purge();
    }

    return 0;
}

void
help(){
    cerr << "Usage: ./calc_gac_hka -v sites.vcf.gz -a ann.gtf.gz -s pop_map.tsv -g mitocarta_genes.txt -m float [options]\n"
         << "\n"
         << "Required:\n"
         << "  -v  all-sites VCF (invariant + biallelic SNP records), prefiltered, optionally gzipped\n"
         << "  -a  GTF annotation with gene & exon records\n"
         << "  -p  population map: [sample][ENA|TNP][M|F], tab-delimited\n"
         << "  -g  mitocarta gene_ids, one per line\n"
         << "\n"
         << "Optional:\n"
         << "  -m  minimum percentage of individuals per population in order to use a SNP"
         << "  -o  output prefix [default: gac_hka]\n"
         << "  -h  this message\n"
         << "\n"
         << "Outputs:\n"
         << "  <prefix>.genes.tsv    per-gene per-population HKA stats\n";
    exit(1);
}


int main(int argc, char *argv[]){

    string vcf, ann, gene_file, arg, pop_file, prefix = "gac_hka";
    bool include_introns;
    
    // expect at least a 4 arguments
    if (argc < 8){
        help();
    }

    for (int i = 1; i < argc; i++){
        arg = argv[i];
        if (arg == "-h"){
            help();
        }
        if (i + 1 >= argc){
            cerr << "Error: " << arg << " is missing a value or is unknown\n";
            exit(EXIT_FAILURE);
        }

        if (arg == "-v"){
            vcf = argv[++i];
        }
        else if (arg == "-a"){
            ann = argv[++i];
        }
        else if (arg == "-m"){
            gene_file = argv[++i];
        }
        else if (arg == "-o"){
            prefix = argv[++i];
        }
        else if (arg == "-p"){
            pop_file = argv[++i];
        }
    }
    
    if (vcf.empty() || ann.empty() || pop_file.empty() || gene_file.empty()){
        cerr << "Error: -v, -a, -s and -m are all required\n";
        help();
    }

    // ensure the necessary input files exist
    const string inputs[4] = {vcf, ann, pop_file, gene_file};

    for (uint i = 0; i < 4; i++){
        if (!file_exists(inputs[i])){
            cerr << "Unable to find " << inputs[i] << '\n';
            exit(1);
        } 
    }

    //
    // get the samples
    //
    vector<Sample*> samples;
    unordered_map<string, uint> sample_index;
    parse_popmap(pop_file, samples, sample_index);

    //
    // load the mitocarta genes
    //
    unordered_set<string> target_genes;
    load_target_genes(gene_file, target_genes);

    //
    // load all the gene objects
    //
    unordered_map<string, Chrom> genome;
    vector<string> chrom_order;
    const uint nsamples = samples.size();
    parse_annotation(ann, genome, target_genes, chrom_order);
    
    // parse the vcf file
    parse_vcf(vcf, samples, sample_index, genome);

    // clean up
    clean_up(samples, genome);

    return 0;
}