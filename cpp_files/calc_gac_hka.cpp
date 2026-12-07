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
using std::strtod;
using std::strtoull;
using std::sort;
using std::sqrt;
using std::erfc; // error function
using std::floor;
using std::isfinite;
using std::unordered_map;
using std::unordered_set;
using std::setprecision;
using std::mt19937_64;
using std::uniform_int_distribution;
using std::make_move_iterator;
using Sequence::HKAdata;
using Sequence::HKAresults;
using Sequence::calcHKA;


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
const string POP_NAMES[3]    = {"Paulina", "Barabara", "Bear_Paw"};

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
    uint  past_par          = 0; // XIX sites from PAR_END onwards (hemizygous in males)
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

    //
    // keep a tracker for each pop
    //
    PopCounts counts[Pop::NPOPS];
    uint og_missing = 0; // sites where outgroup missing gt information
    uint  og_varies = 0; // sites where outgroup is heterozygous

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

    string symbol(void) const {
        return this->name.empty() ? "NA" : this->name;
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
parse_double(const string &val, double &out){
    char *end;
    out = strtod(val.c_str(), &end);
    return !val.empty() && *end == '\0';
}

bool
parse_ulong(const string &val, unsigned long long &out){
    char *end;
    if (val.empty() || val[0] == '-'){
        return false;
    }
    out = strtoull(val.c_str(), &end, 10);
    return *end == '\0';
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
        Pop p = (Pop)pop_id;
        Sample *sample = new Sample(sample_id, s, p, outgroup);
        
        sample_index[sample_id] = samples.size();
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

int
set_min_alleles(vector<Sample*> &samples, uint pop_sizes[Pop::NPOPS], uint n_draws[Pop::NPOPS],
                double &fraction){
    //
    // helper function to calculate the minimum num of alleles statisfying
    // the fraction double, for each population
    //
    
    // first, reset

    for (uint p = 0; p < Pop::NPOPS; p++){
        pop_sizes[p] = 0;
    }

    // second, count
    for (uint i = 0; i < samples.size(); i++){
        if (!samples[i]->is_outgroup()){
            pop_sizes[samples[i]->pop]++;
        }
    }

    // now calculate n for each pop
    for (uint p = 0; p < Pop::NPOPS; p++){
        // 2 = diploid, 1e-9 keeps (e.g., 0.7 * 10 from flooring to 6)
        n_draws[p] = floor(fraction * 2 * pop_sizes[p] + 1e-9);
        if (n_draws[p] < 2){
            cerr << "Error: n = " << n_draws[p] << " allele copies for " << POP_NAMES[p]
                 << "; at least 2 are needed to see polymorphism\n";
            exit(EXIT_FAILURE);
        }
        cerr << POP_NAMES[p] << ": n = " << n_draws[p] << " of " << 2 * pop_sizes[p] << " allele copies\n";
    }

    return 0;
}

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
skip_par(const Gene *gene){
    // checks if this gene is in the hemizygous XIX region

    if (gene->chrom != X){
        return false;
    }

    return gene->start >= PAR_END || gene->end >= PAR_END;
}

int
parse_annotation(const string &ann, unordered_map<string, Chrom> &genome,
                 unordered_set<string> &target_genes, vector<Gene*> &mitocarta_genes, 
                 const bool include_introns){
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
    // keep the GTF's chromosome order, so the output
    // is sorted like the genome rather than by hash
    //
    vector<string> chrom_order;
    unordered_map<string, uint> chrom_rank;

    //
    // create the objects we need to store info
    //
    vector<string> parts;
    vector<Attribute> atrbVec;
    Gene *g;
    string line, chrom, gene_id, gene_name;
    unordered_set<string> found;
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
                    found.insert(gene_id);
                }
                gene_map[chrom][gene_id] = g;

                if (chrom_rank.count(chrom) == 0){
                    chrom_rank[chrom] = chrom_rank.size();
                    chrom_order.push_back(chrom);
                }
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
        for (auto itr = target_genes.begin(); itr != target_genes.end(); itr++){
            if (found.count(*itr) == 0){
                cerr << "Warning: candidate " << *itr << " is not in " << ann << '\n';
            }
        }
    }

    cerr << "Found " << tagged <<  " mitocarta genes in the annotation\n";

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
            if (!jtr->second->is_coding() || skip_par(jtr->second)){
                unplaced += jtr->second->is_mitocarta() ? 1 : 0;
                delete jtr->second;
                continue; // skip non-coding genes or genes on haploid regions
            }
            jtr->second->resolve_regions(include_introns); // collapse & merge exons
            chrom_genes.push_back(jtr->second);
            total++;

            // store for testing
            if (jtr->second->is_mitocarta()){
                mitocarta_genes.push_back(jtr->second);
            }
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
    }

    if (mitocarta_genes.empty()){
        cerr << "Error: none of the candidate genes were found in the annotation or all were in haploid regions\n";
        exit(EXIT_FAILURE);
    }

    //
    // order the candidates like the genome (GTF chromosome order, then start)
    //
    sort(mitocarta_genes.begin(), mitocarta_genes.end(), [&chrom_rank]
        (const Gene *geneA, const Gene *geneB){
            uint rankA = chrom_rank[geneA->chrom], rankB = chrom_rank[geneB->chrom];
            if (rankA != rankB){
                return rankA < rankB;
            }
            if (geneA->start != geneB->start){
                return geneA->start < geneB->start;
            }
            return geneA->id < geneB->id;
        }
    );

    cerr << "Loaded " << total << " genes on autosomes\n";
    if (unplaced > 0){
        cerr << "Warning: " << unplaced << " mitocarta genes are on mitochondria, the Y chromosome, or the hemizygous region on the X\n";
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
        while (!line.empty() && (line.back() == '\n' || line.back() == '\r' || line.back() == ' ')){
            line.pop_back();
        }
        if (!line.empty()){
            targets.insert(line);
        }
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
find_genes(const uint pos, const Chrom *chrom, vector<Gene*> &hits){
    //
    // collect every gene that has an overlap with pos &
    // whether pos is exonic in that gene
    //

    hits.clear();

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
        if (pos <= gene->end && gene->in_region(pos)){
            hits.push_back(gene);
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

    unsigned long val = 0;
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
    return c == 'A' || c == 'C' || c == 'G' || c == 'T' ||
           c == 'a' || c == 'c' || c == 'g' || c == 't';
}

double
watterson_a(const uint nalleles){
    //
    // compute the expected number of segregating sites per
    // unit theta 
    //

    double a = 0.0;

    for (uint n = 1; n < nalleles; n++){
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
    return 0;
}

int
parse_vcf(const string &vcf, vector<Sample *> &samples, const unordered_map<string,uint> &sample_index,
          unordered_map<string, Chrom> &genome, const uint n_draw[Pop::NPOPS], const bool all_filters,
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
    vector<int> alleles[Pop::NPOPS];   // called allele copies per population at this site
    vector<int> pool;                  // space for the randomly selected n genes
    vector<size_t> tabs;               // hold line indices for each tab to avoid allocating seperate strings
    vector<Gene*>  hits;               // all overlapping genes at pos
    
    string line, curChrom;
    uint   pos, ncol = 0;
    int    og_col = -1;
    bool   header = false, on_x = false;
    Chrom *chrom  = nullptr;
    vector<string> parts;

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
                        og_col = (int)i;
                    }
                    else {
                        pop_cols[sample->pop].push_back(i);
                    }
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

        stats.records++;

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
            stats.past_par++;
            continue;
        }

        //
        // check if this pos falls within 1 or more genes
        //
        find_genes(pos, chrom, hits);
        if (hits.empty()){
            stats.outside++;
            continue;
        }

        //
        // FILTER must be PASS or '.' unless the user asked for every record
        //
        if (!all_filters){
            set_field_bounds(line, tabs, 6, fs, fe);
            bool pass = ((fe - fs == 1 && line[fs] == '.') || (line.compare(fs, fe - fs, "PASS") == 0));
            if (!pass){
                stats.filtered++;
                continue;
            }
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
            continue;
        }

        // GT must be the first FORMAT key
        set_field_bounds(line, tabs, 8, fs, fe);
        if (fe - fs < 2 || line[fs] != 'G' || line[fs + 1] != 'T' || (fe - fs > 2 && line[fs + 2] != ':')){
            cerr << "Error: GT is not the first FORMAT key at " << curChrom << ':' << pos << '\n';
            exit(1);
        }

        // get the outgroup allele
        int og_allele, a1, a2;
        set_field_bounds(line, tabs, og_col, fs, fe);
        int ploidy = parse_gt(line, fs, fe, a1, a2);

        if (ploidy == -1){
            cerr << "Error: Malformed outgroup genotype at " << curChrom << ':' << pos << '\n';
            exit(EXIT_FAILURE);
        }
        else if (ploidy == 1){
            stats.haploid_calls++;
        }
        if (ploidy <= 1){
            stats.og_missing++;
            for (uint h = 0; h < hits.size(); h++){
                hits[h]->og_missing++;
            }
            continue;
        }
        if ((uint)a1 > nalt || (uint)a2 > nalt){
            cerr << "Error: Outgroup allele index above the number of ALT alleles at "
                 << curChrom << ':' << pos << '\n';
            exit(EXIT_FAILURE);
        }
        if (a1 == -1){
            stats.og_missing++;
            for (uint h = 0; h < hits.size(); h++){
                hits[h]->og_missing++;
            }
            continue;
        }
        else if (a1 != a2){
            stats.og_varies++;
            for (uint h = 0; h < hits.size(); h++){
                hits[h]->og_varies++;
            }
            continue;
        }
        else {
            og_allele = a1;
        }

        //
        // collect the called ingroup allele copies per population
        //
        for (uint p = 0; p < Pop::NPOPS; p++){
            alleles[p].clear();
            for (uint k = 0; k < pop_cols[p].size(); k++){
                set_field_bounds(line, tabs, pop_cols[p][k], fs, fe);
                int ploidy = parse_gt(line, fs, fe, a1, a2);

                if (ploidy == -1){
                    cerr << "Error: Malformed genotype in column " << pop_cols[p][k] + 1 << " at "
                         << curChrom << ':' << pos << '\n';
                    exit(1);
                }
                if (ploidy == 1){
                    stats.haploid_calls++; // treated as missing
                    continue;
                }
                if (ploidy == 0){
                    continue;
                }
                if ((uint)a1 > nalt || (uint)a2 > nalt){
                    cerr << "Error: Allele index above the number of ALT alleles in column "
                         << pop_cols[p][k] + 1 << " at " << curChrom << ':' << pos << '\n';
                    exit(1);
                }
                alleles[p].push_back(a1);
                alleles[p].push_back(a2);
            }
        }

        //
        // if every gene in hits is not mitocarta,
        // throw it into the background
        //
        bool has_mitocarta = false;
        for (uint h = 0; h < hits.size(); h++){
            if (hits[h]->is_mitocarta()){
                has_mitocarta = true;
                break;
            }
        }

        //
        // enough alleles?
        //
        for (uint p = 0; p < Pop::NPOPS; p++){
            uint m = alleles[p].size();
            if (m < n_draw[p]){
                stats.low_n[p]++;
                for (uint h = 0; h < hits.size(); h++){
                    hits[h]->counts[p].low_n++;
                }
                continue;
            }

            // polymorphic?
            uint seg = is_segregating(alleles[p], n_draw[p], rng, pool);

            // divergence: share of all called alleles that differe from outgroup
            uint diff = 0;
            for (uint i = 0; i < m; i++){
                if (alleles[p][i] != og_allele){
                    diff++;
                }
            }

            double d = (double)diff / (double)m;
            
            stats.used[p]++;
            for (uint h = 0; h < hits.size(); h++){
                PopCounts &c = hits[h]->counts[p];
                c.called++;
                c.S += seg;
                c.D += d;
            }
            if (!has_mitocarta){
                background[p].called++;
                background[p].S += seg;
                background[p].D += d;
            }
        }
    } // end of file parsing

    close_in_filestream(gzipped, gz_fh, txt_fh);

    return 0;
}

int
test_gene(const PopCounts &gene, const PopCounts &bg, uint n, uint min_called, Result &res){
    //
    // two-locus HKA: {mitocarta gene, pooled background}, df = 1
    //

    double theta;

    if (gene.called < min_called){
        res.status = "too_few_called_sites";
        return 1;
    }
    else if (gene.S == 0 && gene.D == 0.0){
        res.status = "no_polymorphism_or_divergence";
        return 1;
    }

    // create the HKAdata struct
    vector<HKAdata> data;
    data.push_back(HKAdata(gene.S, 0, gene.D, n, 1));
    data.push_back(HKAdata(bg.S, 0, bg.D, n, 1));

    HKAresults hka = calcHKA(data);

    theta   = hka.thetas[0];
    res.E_S = theta * watterson_a(n);
    res.E_D = theta * (hka.That + 0.5 * (1.0 + hka.fhat));
    res.X2  = hka.xsq;

    if (!isfinite(res.X2) || res.E_S <= 0.0){
        res.status = "hka_failed";
        return 1;
    }

    res.ratio  = (double)gene.S / res.E_S;
    res.p      = erfc(sqrt(res.X2 / 2.0)); // chi-square upper tail, df = 1
    res.tested = true;
    res.status = "tested";

    return 0;
}

int
benjamini_hochberg(vector<Result> &rows){

    //
    // account for multiple testing by computing q-values
    // within each population. Sort the pvals & then
    // q_i = p_i * T / rank
    //

    vector<uint> idx;
    for (uint i = 0; i < rows.size(); i++){
        if (rows[i].tested){
            idx.push_back(i);
        }
    }

    if (idx.empty()){
        return 0;
    }

    // sort from smallest to largest
    sort(idx.begin(), idx.end(), [&rows](uint a, uint b){
        return rows[a].p < rows[b].p;
    });

    const double T = (double)idx.size();
    double running = 1.0;
    const int num  = (int)idx.size() - 1;

    // iterate from largest to smallest
    for (int r = num; r >= 0; r--){
        double q = rows[idx[r]].p * T / (double)(r + 1);
        running  = q < running ? q : running;
        rows[idx[r]].q = running;
    }

    return 0;
}

int
test_genes(vector<Result> results[Pop::NPOPS], uint bg_genes[Pop::NPOPS], PopCounts background[Pop::NPOPS],
          uint n_draw[NPOPS], unordered_map<string, Chrom> &genome, vector<Gene*> &mitocarta_genes, const uint &min_called){
    //
    // loop through & test each of the mitocarta genes for each population
    //

    //
    // we need to ensure that there are background genes showing
    // some sort of polymorphism (i.e., segregating sites)
    //
    for (uint p = 0; p < Pop::NPOPS; p++){
        if (background[p].called == 0 || background[p].S == 0){
            cerr << "Error: the " << POP_NAMES[p] << " background has no usable sites or no polymorphism\n";
            exit(EXIT_FAILURE);
        }

        for (auto itr = genome.begin(); itr != genome.end(); itr++){
            vector<Gene*> &genes = itr->second.genes;
            for (uint g = 0; g < genes.size(); g++){
                if (!genes[g]->is_mitocarta() && genes[g]->counts[p].called > 0){
                    bg_genes[p]++;
                }
            }
        }
    } // end of first p loop

    //
    // now, test every mitocarta gene
    //
    for (uint p = 0; p < Pop::NPOPS; p++){
        results[p].resize(mitocarta_genes.size());
        for (uint i = 0; i < mitocarta_genes.size(); i++){
            test_gene(mitocarta_genes[i]->counts[p], background[p], n_draw[p], min_called, results[p][i]);
        }
        benjamini_hochberg(results[p]);
    } // end of second p loop

    return 0;
    
}

int
flag_pop_specific(vector<Result> results[NPOPS], double ratio_cut){

    //
    // mark results that show population specific
    // indications of balancing selection
    //

    const uint ngenes = results[0].size();

    for (uint g = 0; g < ngenes; g++){
        for (uint p = 0; p < Pop::NPOPS; p++){
            const Result &focal = results[p][g];
            if (!focal.tested || focal.q >= 0.05 || focal.ratio < ratio_cut){
                continue;
            }

            bool others_non_sig = true;
            for (uint o = 0; o < Pop::NPOPS; o++){
                if (o == p){
                    continue;
                }
                const Result &other = results[o][g];
                if (!other.tested || other.p <= 0.5 || other.ratio >= 1.2){
                    others_non_sig = false;
                    break;
                }
            }
            if (others_non_sig){
                results[p][g].pop_specific = true;
            }
        }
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
write_num(ofstream &out, bool ok, double val){
    //
    // value, or NA for untested genes
    //
    if (ok){
        out << val;
    }
    else {
        out << "NA";
    }

    return 0;
}

void
write_vcf_stats(ofstream &out, const VcfStats &vs, const uint n_draw[Pop::NPOPS]){

    //
    // helper function to print the vcf stats
    //

    out << "\n=== VCF records\n"
        << "  read: " << vs.records << '\n'
        << "  skipped, chromosome with no tested genes (incl. " << Y << ", " << MT << "): "
        << vs.no_gene_chrom << '\n'
        << "  skipped, " << X << " from " << PAR_END << " onwards (past the PAR): " << vs.past_par << '\n'
        << "  skipped, outside tested gene regions: " << vs.outside << '\n'
        << "  skipped, FILTER not PASS: " << vs.filtered << '\n'
        << "  skipped, not a SNP or invariant site (indel, *, N): " << vs.not_snp << '\n'
        << "  skipped, outgroup missing: " << vs.og_missing << '\n'
        << "  skipped, outgroup heterozygous: " << vs.og_varies << '\n';

    for (uint p = 0; p < Pop::NPOPS; p++){
        out << "  " << POP_NAMES[p] << ": " << vs.used[p] << " sites used, " << vs.low_n[p]
            << " skipped with fewer than " << n_draw[p] << " called copies\n";
    }

    if (vs.haploid_calls > 0){
        out << "  haploid genotype calls treated as missing: " << vs.haploid_calls << '\n';
    }
}

int
write_table(const string &path, const vector<Gene*> &mitocarta_genes, const vector<Result> results[Pop::NPOPS]){

    //
    // one row per mitocarta gene per population, untested genes included
    // with NA & the reason in the status column
    //

    ofstream fh;
    open_out(path, fh);

    fh << "#population\tgene_id\tgene_name\tchrom\tstart\tend\tregion_bp\tcalled_sites"
       << "\tlow_n_sites\toutgroup_missing_sites\toutgroup_varies_sites"
       << "\tS\tE_S\tD\tE_D\tS_over_E_S\tX2\tp\tq\tdirection\tpop_specific\tstatus\n";

    for (uint p = 0; p < Pop::NPOPS; p++){
        for (uint g = 0; g < mitocarta_genes.size(); g++){
            const Gene *gene    = mitocarta_genes[g];
            const PopCounts &c  = gene->counts[p];
            const Result &r     = results[p][g];

            fh << POP_NAMES[p] << '\t' << gene->id << '\t' << gene->symbol() << '\t' << gene->chrom << '\t'
               << gene->start << '\t' << gene->end << '\t' << gene->length() << '\t'
               << c.called << '\t' << c.low_n << '\t' << gene->og_missing << '\t' << gene->og_varies << '\t'
               << c.S << '\t';
            write_num(fh, r.tested, r.E_S);
            fh << '\t' << c.D << '\t';
            write_num(fh, r.tested, r.E_D);
            fh << '\t';
            write_num(fh, r.tested, r.ratio);
            fh << '\t';
            write_num(fh, r.tested, r.X2);
            fh << '\t';
            write_num(fh, r.tested, r.p);
            fh << '\t';
            write_num(fh, r.tested, r.q);
            fh << '\t';

            if (!r.tested){
                fh << "NA";
            }
            else if (r.ratio > 1.0){
                fh << "excess";  // more polymorphism than divergence predicts: possible balancing selection
            }
            else {
                fh << "deficit"; // less: sweep or purifying selection
            }

            fh << '\t';
            if (r.pop_specific){
                fh << "yes";
            }
            else {
                fh << "no";
            }
            fh << '\t' << r.status << '\n';
        }
    }

    fh.close();
    return 0;
}

int
write_summary(string outfile, const uint n_draw[Pop::NPOPS], const double ratio_cut,
              const PopCounts background[Pop::NPOPS], const uint bg_genes[Pop::NPOPS],
              const vector<Gene*> &mitocarta_genes, const vector<Result> results[Pop::NPOPS],
              const VcfStats &vs){

    //
    // write a high level summary of the analysis
    //

    ofstream out;
    open_out(outfile, out);

    out << setprecision(4);

    out << "HKA results by population\n"
        << "  each mitocarta gene vs. the pooled background of all other protein-coding genes, df = 1\n"
        << "  q = Benjamini-Hochberg within each population\n";

    for (uint p = 0; p < Pop::NPOPS; p++){
        const PopCounts &b = background[p];

        //
        // how many genes were tested & why the rest were not
        //
        uint tested = 0, few = 0, empty = 0, failed = 0, excess = 0, deficit = 0, specific = 0;
        for (uint g = 0; g < results[p].size(); g++){
            const Result &r = results[p][g];
            if (r.tested){
                tested++;
                if (r.q < 0.05){
                    if (r.ratio > 1.0){
                        excess++;
                    }
                    else {
                        deficit++;
                    }
                }
                if (r.pop_specific){
                    specific++;
                }
            }
            else if (r.status == "too_few_called_sites"){
                few++;
            }
            else if (r.status == "no_polymorphism_or_divergence"){
                empty++;
            }
            else {
                failed++;
            }
        }

        out << "\n=== " << POP_NAMES[p] << '\n'
            << "  n = " << n_draw[p] << " allele copies per site\n"
            << "  background: " << bg_genes[p] << " genes, " << b.called << " sites, S " << b.S
            << ", D " << b.D << ", S/D " << (double)b.S / b.D << '\n'
            << "  tested: " << tested << " of " << results[p].size() << " candidates ("
            << few << " too few called sites, " << empty << " no S or D";
        if (failed > 0){
            out << ", " << failed << " HKA failed";
        }
        out << ")\n";

        //
        // significant genes, excess (possible balancing selection) first
        //
        out << "  significant (q < " << 0.05 << "): " << excess << " excess polymorphism, "
            << deficit << " deficit\n";
        for (uint pass = 0; pass < 2; pass++){
            for (uint g = 0; g < results[p].size(); g++){
                const Result &r = results[p][g];
                if (!r.tested || r.q >= 0.05){
                    continue;
                }
                bool is_excess = r.ratio > 1.0;
                if ((pass == 0 && !is_excess) || (pass == 1 && is_excess)){
                    continue;
                }
                const Gene *gene = mitocarta_genes[g];
                if (is_excess){
                    out << "    excess   ";
                }
                else {
                    out << "    deficit  ";
                }
                out << gene->id << " (" << gene->symbol() << ")  S/E_S " << r.ratio << "  q " << r.q;
                if (r.pop_specific){
                    out << "  population-specific";
                }
                out << '\n';
            }
        }

        out << "  population-specific excess: " << specific << '\n';
    }

    write_vcf_stats(out, vs, n_draw);
    out.close();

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
    cerr << "Usage: ./calc_gac_hka -v sites.vcf.gz -a ann.gtf.gz -p pop_map.tsv -g mitocarta_genes.txt [options]\n"
         << "\n"
         << "Required:\n"
         << "  -v  all-sites VCF (invariant + SNP records) with the ingroups & the outgroup, optionally gzipped\n"
         << "  -a  GTF annotation with gene, exon & CDS records\n"
         << "  -p  population map: [sample][mtType][M|F], tab-delimited. Paulina*, Barabara* & Bear_Paw*\n"
         << "      samples are the ingroups, the single other sample is the outgroup\n"
         << "  -g  mitocarta gene_ids, one per line\n"
         << "\n"
         << "Optional:\n"
         << "  -f  minimum genotyped fraction per population [default: 0.8]\n"
         << "  -i  test whole gene spans (exons + introns) [default: merged exons only]\n"
         << "  -s  random seed for the allele draw [default: 1]\n"
         << "  -c  minimum called sites for a gene to be tested [default: 500]\n"
         << "  -F  use every record, not only FILTER = PASS or .\n"
         << "  -x  S/E_S cutoff for the population-specific list [default: 1.5]\n"
         << "  -o  output prefix [default: gac_hka]\n"
         << "  -h  this message\n"
         << "\n"
         << "Outputs:\n"
         << "  <prefix>.hka.tsv       one row per mitocarta gene per population\n"
         << "  <prefix>.summary.txt   settings, site & gene counts, background, top hits (also printed)\n";
    exit(1);
}


int main(int argc, char *argv[]){

    string val, vcf, ann, gene_file, arg, pop_file, prefix = "gac_hka";
    bool include_introns = false, all_filters = false;
    double fraction = 0.80, ratio_cut = 1.5;
    unsigned long long seed = 1, ulong_val; // seed is 64-bit for the random generator
    uint min_called = 500;
    
    // expect at least a 4 arguments
    if (argc < 9){
        help();
    }

    for (int i = 1; i < argc; i++){
        arg = argv[i];
        if (arg == "-h"){
            help();
        }

        // check flag without values first
        if (arg == "-i"){
            include_introns = true;
            continue;
        }
        else if (arg == "-F"){
            all_filters = true;
            continue;
        }
        else if (i + 1 >= argc){
            cerr << "Error: " << arg << " is missing a value or is unknown\n";
            exit(EXIT_FAILURE);
        }

        val = argv[++i];

        if (arg == "-v"){
            vcf = val;
        }
        else if (arg == "-a"){
            ann = val;
        }
        else if (arg == "-g"){
            gene_file = val;
        }
        else if (arg == "-o"){
            prefix = val;
        }
        else if (arg == "-p"){
            pop_file = val;
        }
        else if (arg == "-f"){
            if (!parse_double(val, fraction) || fraction <= 0.0 || fraction > 1.0){
                cerr << "Error: -f must be a number in (0, 1], got " << val << '\n';
                exit(EXIT_FAILURE);
            }
        }
        else if (arg == "-s"){
            if (!parse_ulong(val, seed)){
                cerr << "Error: -s must be a non-negative integer, got " << val << '\n';
                exit(EXIT_FAILURE);
            }
        }
        else if (arg == "-c"){
            if (!parse_ulong(val, ulong_val) || ulong_val > UINT_MAX){
                cerr << "Error: -c must be a non-negative integer, got " << val << '\n';
                exit(EXIT_FAILURE);
            }
            min_called = (uint)ulong_val;
        }
        else if (arg == "-x"){
            if (!parse_double(val, ratio_cut) || ratio_cut <= 0.0){
                cerr << "Error: -x must be a positive number, got " << val << '\n';
                exit(EXIT_FAILURE);
            }
        }
        else {
            cerr << "Error: unknown option " << arg << '\n';
            help();
        }
    }
    
    if (vcf.empty() || ann.empty() || pop_file.empty() || gene_file.empty()){
        cerr << "Error: -v, -a, -p and -g are all required\n";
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
    // calculate min alleles per population
    //
    uint pop_sizes[NPOPS], n_draw[NPOPS];
    set_min_alleles(samples, pop_sizes, n_draw, fraction);

    //
    // load the mitocarta genes
    //
    unordered_set<string> target_genes;
    load_target_genes(gene_file, target_genes);

    //
    // load all the gene objects
    //
    unordered_map<string, Chrom> genome;
    vector<Gene*> mitocarta_genes;
    parse_annotation(ann, genome, target_genes, mitocarta_genes, include_introns);
    
    // parse the vcf file & grab the variant positions
    // & count the number of covered sites
    mt19937_64 rgn(seed);
    PopCounts background[Pop::NPOPS];
    VcfStats vcfstats;
    parse_vcf(vcf, samples, sample_index, genome, n_draw, all_filters, rgn, background, vcfstats);

    //
    // now test each mitocarta gene
    //

    uint bg_genes[Pop::NPOPS] = {0, 0, 0};
    vector<Result> results[Pop::NPOPS];
    test_genes(results, bg_genes, background, n_draw, genome, mitocarta_genes, min_called);

    //
    // flag genes showing signs of pop-specific balancing selection
    //
    flag_pop_specific(results, ratio_cut);

    //
    // write the results
    //
    write_table(prefix + ".hka.tsv", mitocarta_genes, results);
    write_summary(prefix + ".summary.txt", n_draw, ratio_cut, background, bg_genes, mitocarta_genes, results, vcfstats);

    cerr << "Wrote " << prefix << ".hka.tsv & " << prefix << ".summary.txt\n";

    // clean up
    clean_up(samples, genome);

    return 0;
}