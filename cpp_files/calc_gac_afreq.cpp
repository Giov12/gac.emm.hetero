#include <iostream>
#include <fstream>
#include <sstream>
#include <sys/stat.h>
#include <string>
#include <vector>
#include <zlib.h>
#include <iomanip>
#include <cmath>
#include <algorithm>
#include <utility>
#include <unordered_map>
#include <unordered_set>

using std::string;
using std::fstream;
using std::ifstream;
using std::ofstream;
using std::vector;
using std::cerr;
using std::cout;
using std::find;
using std::stoi;
using std::sort;
using std::fabs; // abosulte vals for floating vals
using std::pair;
using std::unordered_map;
using std::unordered_set;
using std::setprecision;

//
// Some custom code tailored towards finding informative sites based on allele
// frequency differences across the genome. The code additionally discriminates
// sites at multiple levels (genome-wide, protein-coding wide, mitocarta wide)
// for different categorizations of individuals: TNP, ENA, Bear Paw, Paulina, etc..
//
//     d_pop  = AF(Barabara) - AF(Paulina)          (TNP lake - ENA lake)
//     d_mito = AF(Bear Paw TNP) - AF(Bear Paw ENA) (TNP fish - ENA fish, same pond)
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
const uint   NGRID           = 4;          // thresholds per axis in the grid
const double epsilon         = 1e-9;       // buffer for comparing floats (avoid rounding errors)

//
// grid thresholds
// The grid is a table of how many candidate sites you get at different levels of strictness.
//
const double POP_THRESH[NGRID]  = {0.50, 0.70, 0.90, 1.00};
const double MITO_THRESH[NGRID] = {0.25, 0.50, 0.75, 1.00};

// for logging and writing
const string TYPE_LABELS[2]  = {"cds", "gene_body"};
const string GROUP_LABELS[4] = {"Barabara", "Paulina", "Bear_Paw_TNP", "Bear_Paw_ENA"};

const string SEX_LABELS[3] = {"all", "M", "F"};


enum mtType {
    ENA = 0,
    TNP = 1
};

enum SexInfo {
    Male   = 0,
    Female = 1,
};

//
// populations. A sample can belong to several at once:
// e.g. a Paulina fish is in ENA_all and Paulina
//
enum Pop {
    BEAR_PAW  = 0,
    PAULINA   = 1,
    BARABARA  = 2,
    NPops     = 3
};


//
// the four allele-frequency groups
//
enum Group {
    G_BARABARA = 0,
    G_PAULINA  = 1,
    G_BP_TNP   = 2,
    G_BP_ENA   = 3,
    NGroups    = 4
};

//
// struct specific for genes
//
enum GeneSiteType {
    CDS     = 0,
    BODY    = 1, // exon + intron
    NGTypes = 2
};

//
// per gene & region result filled in after the vcf is read
//
struct GeneStat {
    bool   eligible = false; // enough sites
    double score    = 0.0;   // mean signed d_mito, real labels
    double p_tnp    = 1.0;   // fraction of labelings with a score >= the real one
    double p_ena    = 1.0;   // fraction of labelings with a score <= the real one
};

//
// helper to hold onto some of the parameters
// from the the user's input
//
struct ScanParams {
    uint   min_bp       = 10;   // min Bear Paw fish called (of 12)
    uint   min_source   = 8;    // min fish called in Barabara & in Paulina
    uint   min_minor    = 2;    // min copies of the minor allele in Bear Paw
    double min_pop_gene = 0.50; // min |d_pop| for a site to enter the gene scores
    uint   min_sites    = 5;    // min sites for a gene score
    uint   min_genes    = 5;    // min scored genes for a pathway
};

struct Interval {
    uint start;
    uint end;
};

struct Attribute {
    string key;
    string val;
};

//
// helper struct for permutations when
// shuffling around the bear paw samples
//
struct Labelings {
    vector<vector<uint>> tnp;
    vector<vector<uint>> ena;
    uint real = 0; // index of the real labeling
    uint nbp  = 0; // Bear Paw fish
};

class Sample {
private:
    Pop     _pop;
    mtType  _mtype;
    SexInfo _sex;
    bool    _in_vcf = false;
public:
    string id; // position among bear paw samples
    int    bp_index = -1;

    Sample(string &id, Pop p, mtType m, SexInfo s){
        this->id     = id;
        this->_pop   = p;
        this->_mtype = m;
        this->_sex   = s;
    }

    ~Sample(){}

    mtType mt(void) const {
        return this->_mtype;
    }

    SexInfo sex(void) const {
        return this->_sex;
    }
    
    Pop pop(void){
        return this->_pop;
    }

    void mark_present(void){
        this->_in_vcf = true;
    }

    bool in_vcf(void) const {
        return this->_in_vcf;
    }
};

class Gene {
private:
    bool _mitocarta = false;

public:
    string           id;
    string           name;
    string           symbol;
    string           chrom;
    uint             start;
    uint             end;
    vector<Interval> cds;
    vector<string>   pathways;
    GeneStat stat[GeneSiteType::NGTypes];

    //
    // signed d_mito summed over sites, one entry per labeling & region
    // the number of sites does not depend on the labeling
    //
    vector<double> sums;
    uint nsites[GeneSiteType::NGTypes] = {0, 0};

    Gene (string id_, string name, string chrom, uint start, uint end){
        this->id    = id_;
        this->name  = name;
        this->chrom = chrom;
        this->start = start;
        this->end   = end;
    };
    
    ~Gene(){
        this->cds.clear();
    }

    string label(void) const {
        return this->symbol.empty() ? this->id : this->symbol;
    }

    void add_cds(Interval iv){
        //
        // just add the cds coordinates for now
        // & then we will resolve
        // them at the end
        //

        this->cds.push_back(iv);
    }

    void resolve_cds(void){
        //
        // de-duplicate & merge overlapping intervals
        //

        // handles empty
        if (this->cds.size() < 2){
            return;
        }

        vector<Interval> resolved;

        const int count = this->cds.size();
        resolved.reserve(count);

        //
        // sort to then just go one by one
        //
        sort(this->cds.begin(), this->cds.end(), []
            (const Interval &cds1, const Interval &cds2){
                if (cds1.start == cds2.start){
                    return cds1.end < cds2.end;
                }
                return cds1.start < cds2.start;
            }
        );

        resolved.push_back(this->cds.front());
        int i = 1;

        while (i < count){
            Interval &prev = resolved.back();
            Interval &next = this->cds[i];

            // is there overlap?
            if (next.start <= prev.end){
                if (next.end > prev.end){ // merge if true
                    prev.end = next.end;
                }
            }
            else {
                resolved.push_back(next);
            }
            i++;
        }
        this->cds = resolved;
    }

    bool is_cds(uint pos){
        //
        // coding sites are ordered,
        // so just see if there is an overlap
        //

        for (uint i = 0; i < this->cds.size(); i++){
            const Interval &iv = this->cds[i];
            if (iv.start <= pos && pos <= iv.end){
                return true;
            }
        }
        // no overlap
        return false;
    }

    void init_sums(const uint nlab){
        this->sums.assign(nlab * GeneSiteType::NGTypes, 0.0);
    }

    double mean(uint gt, uint lab, uint nlab) const {
        return this->sums[gt * nlab + lab] / this->nsites[gt];
    }

    void tag(void){
        this->_mitocarta = true;
    }

    bool is_mitocarta(void){
        return this->_mitocarta;
    }

    bool is_coding(void) const {
        return !this->cds.empty();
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

class Pathway {
public:
    string         name;
    string         hierarchy;
    uint           level;
    uint           nsymbols = 0; // human symbols listed
    vector<Gene*>  genes;        // stickleback genes the symbols map to

    Pathway(string name, string hierarchy, uint level){
        this->name      = name;
        this->hierarchy = hierarchy;
        this->level     = level;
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

string
strip(const string &str){
    // similar to python's .strip() default 
    int a = 0, b = str.size();

    while (a < b && (str[a] == ' ' || str[a] == '\t' || str[a] == '"')){
        a++;
    }
    while (b > a && (str[b - 1] == ' ' || str[b - 1] == '\t' || str[b - 1] == '"')){
        b--;
    }
    return str.substr(a, b - a);
}

int
parse_popmap(const string &pop_file, vector<Sample*> &samples, unordered_map<string, uint> &sample_index){

    //
    // read in the tsv file that contains the population map that includes
    // mtType and Sex info
    //

    ifstream fh(pop_file);

    if (!fh.is_open()){
        cerr << "Error: Unable to open " << pop_file << '\n';
        exit(EXIT_FAILURE);
    }

    string line, sample_id, pop, mt;
    vector<string> parts;
    uint other = 0;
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
        if (mt != "ENA" && mt != "TNP"){
            cerr << "Error: Found an invalid mt-type. Expected ENA or TNP in column 2 in pop map."
                 << " Offending line:\n" << line;
            exit(EXIT_FAILURE);
        }

        mtType  m = pop == "ENA" ? mtType::ENA : mtType::TNP;
        SexInfo s = sex == 'M' ? SexInfo::Male : SexInfo::Female;
        
        
        //
        // now determine the populations that will be assigned to this sample
        //

        Pop p;

        if (starts_with(sample_id, BP_PREFIX)){
            p = Pop::BEAR_PAW;
        }
        else if (starts_with(sample_id, PAULINA_PREFIX)){
            p = Pop::PAULINA;
        }
        else if (starts_with(sample_id, BARABARA_PREFIX)){
            p = Pop::BARABARA;
        }
        else {
            other++;
            continue;
        }

        Sample *sample = new Sample(sample_id, p, m, s);
        sample_index[sample_id] = samples.size();
        samples.push_back(sample);        
    }

    fh.close();

    if (samples.empty()){
        cerr << "No samples were found in the population map\n";
        exit(EXIT_FAILURE);
    }

    //
    // Barabara must all be TNP & Paulina all ENA, otherwise d_pop is not a mitotype axis
    //
    uint counts[Pop::NPops] = {0}, bp = 0;

    for (uint s = 0; s < samples.size(); s++){
        Sample *sample = samples[s];
        counts[sample->pop()]++;
        
        if (sample->pop() == Pop::BARABARA && sample->mt() != mtType::TNP){
            cerr << "Warning: Barabara sample " << sample->id << " is not TNP\n";
        }
        else if (sample->pop() == Pop::PAULINA && sample->mt() != mtType::ENA){
            cerr << "Warning: Paulina sample " << sample->id << " is not ENA\n";
        }
        
        if (sample->pop() == Pop::BEAR_PAW){
            sample->bp_index = bp++;
        }
    }

    cerr << "Loaded " << samples.size() << " samples from " << pop_file
         << " (Bear_Paw " << counts[Pop::BEAR_PAW] << ", Paulina " << counts[Pop::PAULINA]
         << ", Barabara " << counts[Pop::BARABARA] << "; " << other << " other samples ignored)\n";

    return 0;

};

int
n_choose_k(const uint n, const uint k, const uint first, vector<uint> &cur, vector<vector<uint>> &out){
    //
    // recursively pick k from n, in every way
    //
    if (cur.size() == k){
        out.push_back(cur);
        return;
    }
    for (uint i = first; i < n; i++){
        cur.push_back(i);
        n_choose_k(n, k, i + 1, cur, out);
        cur.pop_back();
    }

    return 0;
}

int
shuffle_bear_paw(const vector<Sample*> &samples, Labelings &labs){
    //
    // sex-aware shuffling of bear paw samples to create a null
    // distribution irrespective of mt-type
    //

    vector<uint> sex_bp[2]; // sex indices
    vector<bool> is_tnp;
    uint real_tnp[2] = {0, 0};

    for (uint i = 0; i < samples.size(); i++){
        Sample *sample = samples[i];
        if (sample->pop() != Pop::BEAR_PAW){
            continue;
        }
        sex_bp[sample->sex()].push_back(sample->bp_index);
        is_tnp.push_back(sample->mt() == mtType::TNP);
        real_tnp[sample->sex()] += sample->mt() == mtType::TNP ? 1 : 0;
    }

    labs.nbp = is_tnp.size();

    if (labs.nbp < 4 || real_tnp[0] + real_tnp[1] == 0 || real_tnp[0] + real_tnp[1] == labs.nbp){
        cerr << "Error: need both mitotypes in Bear Paw\n";
        exit(EXIT_FAILURE);
    }

    // choices within each sex
    vector<vector<uint>> picks[2];
    for (uint i = 0; i < 2; i++){
        vector<uint> cur;
        n_choose_k(sex_bp[i].size(), real_tnp[i], 0, cur, picks[i]);
    }
    
    for (uint i = 0; i < picks[0].size(); i++){
        for (uint j = 0; j < picks[1].size(); j++){
            vector<bool> lab_tnp(labs.nbp, false); // initialize as false

            for (uint k = 0; k < picks[0][i].size(); k++){
                lab_tnp[sex_bp[0][picks[0][i][k]]] = true;
            }

            for (uint k = 0; k < picks[1][j].size(); k++){
                lab_tnp[sex_bp[1][picks[1][j][k]]] = true;
            }

            vector<uint> tnp, ena;
            for (uint k = 0; k < labs.nbp; k++){
                if (lab_tnp[k]){
                    tnp.push_back(k);
                }
                else {
                    ena.push_back(k);
                }
            }

            // record where the real tnp labelling is
            if (lab_tnp == is_tnp){
                labs.real = labs.tnp.size();
            }
            labs.tnp.push_back(tnp);
            labs.ena.push_back(ena);

        } // end of j
    } // end of i

    cerr << "Bear Paw: " << labs.nbp << " fish (" << real_tnp[SexInfo::Female] << " TNP of "
         << sex_bp[SexInfo::Female].size() << " females, " << real_tnp[SexInfo::Male] << " TNP of "
         << sex_bp[SexInfo::Male].size() << " males); " << labs.tnp.size()
         << " within-sex labelings, the real one included\n";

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

int
parse_annotation(const string &ann, unordered_map<string, Chrom> &genome,
                 unordered_map<string, string> &id_to_symbol, const uint nlab,
                 vector<string> &chrom_order, unordered_map<string, Gene*> &gene_map){
    //
    // collect all protein-coding genes and tag the mitocarta genes
    //

    bool gzipped = is_compressed(ann);
    gzFile gz_fh = NULL;
    ifstream txt_fh;

    open_in_filestream(gzipped, gz_fh, txt_fh, ann);

    // chr -> gene_id -> Gene
    unordered_map<string, unordered_map<string, Gene*>> temp;

    vector<string> parts;
    vector<Attribute> atrbVec;
    Gene *g;
    string line, chrom, gene_id, gene_name;
    uint start, end, tagged = 0;

    while (read_line(gzipped, gz_fh, txt_fh, line)){
        if (line.empty() || line[0] == '#'){
            continue;
        }

        parse_tabular(line, parts);
        if (parts.size() < 9){
            cerr << "Malformed line in " << ann << '\n' << line;
            exit(1);
        }

        if (parts[2] != "gene" && parts[2] != "stop_codon" && parts[2] != "CDS"){
            continue;
        }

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
            g        = new Gene(gene_id, gene_name, chrom, start, end);
            auto itr = id_to_symbol.find(gene_id);
            if (itr != id_to_symbol.end()){
                g->symbol = itr->second;
                g->tag();
                tagged++;
            }
            temp[chrom][gene_id] = g;
        }
        else if (temp[chrom].find(gene_id) != temp[chrom].end()){
            Interval cds{start, end}; // this could be the stop codon as well
            temp[chrom][gene_id]->add_cds(cds);
        }
        else {
            cerr << "Malformed annotations. CDS or stop_codon came before gene entry. "
                 << "Offending line:\n" << line;
            exit(1);
        }
    }

    close_in_filestream(gzipped, gz_fh, txt_fh);

    if (temp.empty()){
        cerr << "No genes were found in " << ann << '\n';
        exit(1);
    }
    else if (tagged != id_to_symbol.size()){
        cerr << "Error: Not every gene_id in the gene list was found in the annotation\n";
        exit(EXIT_FAILURE);
    }

    uint total = 0, mito_kept = 0;
    for (auto itr = temp.begin(); itr != temp.end(); itr++){
        chrom = itr->first;
        unordered_map<string, Gene*> &genes = itr->second;

        if (chrom == MT || chrom == Y){
            for (auto jtr = genes.begin(); jtr != genes.end(); jtr++){
                delete jtr->second;
            }
            continue;
        }

        vector<Gene*> &chrom_genes = genome[chrom].genes;
        chrom_genes.reserve(genes.size());

        for (auto jtr = genes.begin(); jtr != genes.end(); jtr++){
            if (!jtr->second->is_coding()){
                delete jtr->second; // skip non-coding genes
                continue;
            }
            jtr->second->resolve_cds();
            jtr->second->init_sums(nlab);
            chrom_genes.push_back(jtr->second);
            gene_map[jtr->first] = jtr->second;
            mito_kept += jtr->second->is_mitocarta() ? 1 : 0;
            total++;
        }

        sort(chrom_genes.begin(), chrom_genes.end(), []
            (const Gene *geneA, const Gene *geneB){
                if (geneA->start == geneB->start){
                    return geneA->end < geneB->end;
                }
                return geneA->start < geneB->start;
            }
        );

        // precompute the running gene ends for binary search
        uint furthest = 0;
        vector<uint> &ends = genome[chrom].ends;
        ends.resize(chrom_genes.size());
        for (uint n = 0; n < chrom_genes.size(); n++){
            furthest = furthest >= chrom_genes[n]->end ? furthest : chrom_genes[n]->end;
            ends[n]  = furthest;
        }
        chrom_order.push_back(chrom);
    }

    sort(chrom_order.begin(), chrom_order.end());

    cerr << "Loaded " << total << " protein-coding genes (" << mito_kept << " MitoCarta)\n";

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
load_gene_symbols(const string &sym_file, unordered_map<string, string> &id_to_symbol,
                  unordered_map<string, vector<string>> &symbol_to_ids){

    //
    // Tsv [stickleback gene_id][human symbol], one MitoCarta ortholog per line
    //

    ifstream fh(sym_file);

    if (!fh.is_open()){
        cerr << "Error: Could not open the file " << sym_file << '\n';
        exit(1);
    }

    string line;
    vector<string> parts;

    while (getline(fh, line)){
        while (!line.empty() && line.back() == '\r'){
            line.pop_back();
        }
        if (line.empty() || line[0] == '#'){
            continue;
        }
        parse_tabular(line, parts);
        if (parts.size() != 2){
            cerr << "Error: expected [gene_id][symbol] in " << sym_file << ". Offending line:\n" << line << '\n';
            exit(EXIT_FAILURE);
        }
        string gene_id = strip(parts[0]);
        string symbol  = strip(parts[1]);

        // shouldn't happen but its not an expensive check (duplicate entries)
        if (id_to_symbol.count(gene_id) > 0){
            continue; 
        }
        id_to_symbol[gene_id] = symbol;
        symbol_to_ids[symbol].push_back(gene_id);
    }

    fh.close();

    if (id_to_symbol.empty()){
        cerr << "Error: No gene_ids were found in " << sym_file << '\n';
        exit(EXIT_FAILURE);
    }

    cerr << "Loaded " << id_to_symbol.size() << " MitoCarta gene_ids ("
         << symbol_to_ids.size() << " human symbols)\n";

    return 0;
}

int
load_pathways(const string &path_file, vector<Pathway> &pathways,
              unordered_map<string, vector<string>> &symbol_to_ids){
    //
    // load in the MitoPathways table & map each human symbol to the
    // stickleback gene_ids
    //

    ifstream fh(path_file);

    if (!fh.is_open()){
        cerr << "Error: Could not open the file " << path_file << '\n';
        exit(1);
    }

    string line;
    vector<string> fields;
    unordered_set<string> unmapped;
    bool header_seen = false;
    const string sep = " > "; // pathway hierarchy separator

    while (getline(fh, line)){
        while (!line.empty() && (line.back() == '\r' || line.back() == ' ')){
            line.pop_back();
        }
        if (line.empty()){
            continue;
        }
        if (!header_seen){
            header_seen = true;
            if (starts_with(line, "MitoPathway")){
                continue;
            } 
        }

        parse_tabular(line, fields);

        if (fields.size() != 3){
            cerr << "Error: expected 3 tab-delimited columns [pathway][hierarchy][genes] in " << path_file
                 << ". Offending line:\n" << line << '\n';
            exit(EXIT_FAILURE);
        }

        string name      = strip(fields[0]);
        string hierarchy = strip(fields[1]);

        // walk down the " > " separated heirarchy string
        uint  level = 1;
        size_t  idx = hierarchy.find(sep);
        size_t last = 0;

        while (idx != string::npos){
            level++;
            last = idx + sep.size();
            idx  = hierarchy.find(sep, last);
        }

        // print a warning if this pathway is unexpectedly formatted
        if (strip(hierarchy.substr(last)) != name){
            cerr << "Warning: hierarchy does not end with the pathway name for " << name
                 << " (" << hierarchy << ")\n";
        }

        Pathway pw(name, hierarchy, level);

        // gene symbols are ", " delimited
        const string &glist = strip(fields[2]);
        size_t start = 0, N = glist.size();
        unordered_set<string> seen;
        string symbol;

        while (start <= N){
            size_t next = glist.find(',', start);
            
            if (next == string::npos){
                symbol = strip(glist.substr(start));
            }
            else {
                symbol = strip(glist.substr(start, next - start));
            }

            if (!symbol.empty() && seen.count(symbol) == 0){
                seen.insert(symbol);
                pw.nsymbols++;
                auto itr = symbol_to_ids.find(symbol);
                if (itr == symbol_to_ids.end()){
                    unmapped.insert(symbol);
                }
            }

            if (next == string::npos){
                break;
            }
            start = next + 1;
        } // end of while

        pathways.push_back(pw);
    }

    fh.close();

    if (pathways.empty()){
        cerr << "Error: No pathways were found in " << path_file << '\n';
        exit(EXIT_FAILURE);
    }

    uint nlevel[16] = {0};
    for (uint i = 0; i < pathways.size(); i++){
        if (pathways[i].level < 16){
            nlevel[pathways[i].level]++;
        }
    }

    cerr << "Loaded " << pathways.size() << " pathways (";
    for (uint l = 1; l < 16; l++){
        if (nlevel[l] > 0){
            cerr << " level " << l << ": " << nlevel[l];
        }
    }
    cerr << " ); " << unmapped.size() << " human symbols have no stickleback ortholog in the gene list\n";
    
    return 0;
}

int
find_genes(const uint pos, const Chrom *chrom, vector<Gene*> &hits, vector<bool> &in_cds){
    //
    // collect every gene that has an overlap with pos &
    // whether pos is within a coding region in that gene
    //

    hits.clear();
    in_cds.clear();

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
            in_cds.push_back(gene->is_cds(pos));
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
    return c == 'A' || c == 'C' || c == 'G' || c == 'T' ||
           c == 'a' || c == 'c' || c == 'g' || c == 't';
}

uint
grid_level(double value, const double thresh[NGRID]){
    //
    // number of thresholds that |value| reaches (0 to NGRID)
    //
    uint n = 0;
    while (n < NGRID && fabs(value) + epsilon >= thresh[n]){
        n++;
    }
    return n;
}

int
write_candidate_header(ofstream &fh){

    fh << "#chrom\tpos\tref\talt";
    
    for (uint i = 0; i < Group::NGroups; i++){
        fh << "\taf_" << GROUP_LABELS[i];
    }

    for (uint i = 0; i < Group::NGroups; i++){
        fh << "\tn_" << GROUP_LABELS[i];
    }

    fh << "\td_pop\td_mito\talt_mitotype\tsite_rank\tregion\tgene_ids\tsymbols\tmitocarta\n";
    return 0;
}

int
parse_vcf(const string &vcf, vector<Sample *> &samples, const unordered_map<string,uint> &sample_index,
          unordered_map<string, Chrom> &genome, const Labelings &labs, const ScanParams &par,
          const string &prefix, vector<ulong> &grid_hist){

    //
    // scan every biallelic SNP, write the candidates, fill the grid histogram
    // & add each site's signed d_mito (every labeling) to the genes it sits in
    //
    // grid_hist is indexed [lab][pop level][mito level][agree], levels 0..NGRID
    //

    bool gzipped = is_compressed(vcf);
    gzFile gz_fh = NULL;
    ifstream txt_fh;

    open_in_filestream(gzipped, gz_fh, txt_fh, vcf);
    const uint nsamples = samples.size();
    const uint nlab     = labs.tnp.size();
    const uint L        = NGRID + 1;

    ofstream cand(prefix + ".candidates.tsv");
    if (!cand.is_open()){
        cerr << "Error: could not write " << prefix << ".candidates.tsv\n";
        exit(EXIT_FAILURE);
    }
    write_candidate_header(cand);
    cand << std::fixed << setprecision(4);

    vector<int>    col_to_sample;
    vector<size_t> tabs;
    vector<Gene*>  hits;
    vector<bool>   hit_cds;
    vector<string> parts;

    // Bear Paw records (-1 = not called) & per labeling signed d_mito
    vector<int>    bp_dose(labs.nbp, -1);
    vector<double> signed_mito(nlab, 0.0);

    string line, curChrom;
    uint   pos, ncol = 0;
    bool   header = false, on_x = false;
    Chrom *chrom  = nullptr;

    // counters for logging to standard error
    ulong records = 0, snps = 0, skip_chrom = 0, skip_x = 0, skip_indel = 0, skip_multi = 0, invariant = 0;
    ulong skip_called = 0, skip_minor = 0, scanned = 0, genic = 0, candidates = 0, gene_sites = 0;
    ulong haploid_calls = 0;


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
                col_to_sample.assign(ncol - 9, -1);
                uint unmapped = 0;
                for (uint i = 9; i < ncol; i++){
                    auto itr = sample_index.find(parts[i]);
                    if (itr == sample_index.end()){
                        cerr << "Warning: VCF sample " << parts[i] << " is not int he popmap. Ignorning..\n";
                        unmapped++;
                        continue;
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

        if (line.compare(0, first_tab, curChrom) != 0 || curChrom.size() != first_tab){
            curChrom = line.substr(0, first_tab);
            auto itr = genome.find(curChrom);
            chrom    = itr == genome.end() ? nullptr : &itr->second;
            on_x     = curChrom == X;
        }

        if (curChrom == MT || curChrom == Y){
            skip_chrom++;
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

        //
        // REF must be a single base record
        //
        set_field_bounds(line, tabs, 3, fs, fe);
        if (fe - fs != 1 || !is_base(line[fs])){
            skip_indel++;
            continue;
        }
        char ref = line[fs];

        //
        // ALT must be a SNP (invariant sites are skipped)
        //
        set_field_bounds(line, tabs, 4, fs, fe);
        if (fe - fs == 1 && line[fs] == '.'){
            invariant++;
            continue;
        }
        else if (line.find(',', fs) < fe){
            skip_multi++;
            continue;
        }
        else if (fe - fs != 1 || !is_base(line[fs])){
            skip_indel++;
            continue;
        }
        char alt = line[fs];
        snps++;

        //
        // males are hemizygous past the PAR, so the whole region is skipped
        //
        if (on_x && pos > PAR_END){
            skip_x++;
            continue;
        }

        // GT must be the first FORMAT key
        set_field_bounds(line, tabs, 8, fs, fe);
        if (fe - fs < 2 || line[fs] != 'G' || line[fs + 1] != 'T' || (fe - fs > 2 && line[fs + 2] != ':')){
            cerr << "Error: GT is not the first FORMAT key at " << curChrom << ':' << pos << '\n';
            exit(1);
        }


        //
        // allele counts per group 
        //
        uint alt_n[Group::NGroups]    = {0};
        uint called_n[Group::NGroups] = {0}; // fish called
        uint bp_called = 0, bp_alt = 0;

        for (uint k = 9; k < ncol; k++){

            int s = col_to_sample[k - 9];
            if (s < 0){
                continue;
            }
            Sample *sample = samples[s];

            set_field_bounds(line, tabs, k, fs, fe);
            int a1, a2;
            int ploidy = parse_gt(line, fs, fe, a1, a2);

            if (ploidy == -1){
                cerr << "Error: Malformed genotype for " << sample->id << " at "
                     << curChrom << ':' << pos << '\n';
                exit(1);
            }
            if (sample->pop() == Pop::BEAR_PAW){
                bp_dose[sample->bp_index] = -1;
            }
            if (ploidy == 0){
                continue;
            }
            if (ploidy == 1){
                haploid_calls++;
                continue;
            }
            if (a1 > 1 || a2 > 1){
                cerr << "Error: Allele index above the number of ALT alleles for "
                     << sample->id << " at " << curChrom << ':' << pos << '\n';
                exit(1);
            }

            uint dose = (uint)(a1 + a2);
            Group g;
            if (sample->pop() == Pop::BARABARA){
                g = Group::G_BARABARA;
            }
            else if (sample->pop() == Pop::PAULINA){
                g = Group::G_PAULINA;
            }
            else {
                g = sample->mt() == mtType::TNP ? Group::G_BP_TNP : Group::G_BP_ENA;
                bp_dose[sample->bp_index] = dose;
                bp_called++;
                bp_alt += dose;
            }
            alt_n[g]    += dose;
            called_n[g] += 1;
        } // end of k

        //
        // apply some of the parameter filters based on sample counts
        //
        if (bp_called < par.min_bp || called_n[Group::G_BARABARA] < par.min_source ||
            called_n[Group::G_PAULINA] < par.min_source || called_n[Group::G_BP_TNP] == 0 ||
            called_n[Group::G_BP_ENA] == 0){
            skip_called++;
            continue;
        }
        uint bp_minor = bp_alt <= 2 * bp_called - bp_alt ? bp_alt : 2 * bp_called - bp_alt;
        if (bp_minor < par.min_minor){
            skip_minor++;
            continue;
        }
        scanned++;

        //
        // calculate the allele frequency per group
        //
        double af[Group::NGroups];
        for (uint g = 0; g < Group::NGroups; g++){
            af[g] = (double)alt_n[g] / (2.0 * called_n[g]);
        }

        double d_pop  = af[Group::G_BARABARA] - af[Group::G_PAULINA];
        double d_mito = af[Group::G_BP_TNP] - af[Group::G_BP_ENA];
        uint   pop_lv = grid_level(d_pop, POP_THRESH);

        if (pop_lv == 0 && fabs(d_pop) + epsilon < par.min_pop_gene){
            continue; // nothing left to do at this site
        }

        //
        // signed d_mito for every labeling: > 0 means the TNP fish carry more of
        // the allele that is more common in Barabara
        //
        double sign = d_pop > 0 ? 1.0 : (d_pop < 0 ? -1.0 : 0.0);

        for (uint l = 0; l < nlab; l++){
            uint ta = 0, tn = 0, ea = 0, en = 0;
            const vector<uint> &tnp = labs.tnp[l];
            const vector<uint> &ena = labs.ena[l];
            for (uint i = 0; i < tnp.size(); i++){
                if (bp_dose[tnp[i]] >= 0){
                    ta += bp_dose[tnp[i]];
                    tn += 2;
                }
            }
            for (uint i = 0; i < ena.size(); i++){
                if (bp_dose[ena[i]] >= 0){
                    ea += bp_dose[ena[i]];
                    en += 2;
                }
            }
            // a labeling can leave a group uncalled only if min_bp is set very low
            double dm = (tn > 0 && en > 0) ? (double)ta / tn - (double)ea / en : 0.0;
            signed_mito[l] = sign * dm;
        }

        //
        // grid: every labeling, by pop level, mito level & direction
        //
        if (pop_lv > 0){
            for (uint l = 0; l < nlab; l++){
                uint mito_lv = grid_level(signed_mito[l], MITO_THRESH);
                uint agree   = signed_mito[l] > 0 ? 1 : 0;
                grid_hist[((l * L + pop_lv) * L + mito_lv) * 2 + agree]++;
            }
        }

        //
        // genes at this site
        //
        find_genes(pos, chrom, hits, hit_cds);
        if (!hits.empty()){
            genic++;
        }

        if (fabs(d_pop) + epsilon >= par.min_pop_gene){
            for (uint h = 0; h < hits.size(); h++){
                Gene *gene = hits[h];
                for (uint gt = 0; gt < GeneSiteType::NGTypes; gt++){
                    if (gt == GeneSiteType::CDS && !hit_cds[h]){
                        continue;
                    }
                    gene->nsites[gt]++;
                    double *row = &gene->sums[gt * nlab];
                    for (uint l = 0; l < nlab; l++){
                        row[l] += signed_mito[l];
                    }
                }
            }
            gene_sites++;
        }

        //
        // candidate: both differences large & in the same direction
        //
        double real_signed = signed_mito[labs.real];
        if (pop_lv > 0 && real_signed > 0 && fabs(d_mito) + epsilon >= MITO_THRESH[0]){

            // fraction of labelings with a signed d_mito at least this large
            uint nge = 0;
            for (uint l = 0; l < nlab; l++){
                nge += signed_mito[l] + epsilon >= real_signed ? 1 : 0;
            }

            string region = "intergenic", ids, syms;
            bool   mito   = false;
            for (uint h = 0; h < hits.size(); h++){
                if (hit_cds[h]){
                    region = "cds";
                }
                else if (region != "cds"){
                    region = "intron_utr";
                }
                ids  += (h > 0 ? "," : "") + hits[h]->id;
                syms += (h > 0 ? "," : "") + hits[h]->label();
                mito  = mito || hits[h]->is_mitocarta();
            }

            cand << curChrom << '\t' << pos << '\t' << ref << '\t' << alt;
            for (uint g = 0; g < Group::NGroups; g++){
                cand << '\t' << af[g];
            }
            for (uint g = 0; g < Group::NGroups; g++){
                cand << '\t' << called_n[g];
            }
            cand << '\t' << d_pop << '\t' << d_mito << '\t' << (d_mito > 0 ? "TNP" : "ENA")
                 << '\t' << (double)nge / nlab      << '\t' << region << '\t'
                 << (ids.empty() ? "." : ids)       << '\t' << (syms.empty() ? "." : syms) << '\t'
                 << (mito ? "yes" : "no")           << '\n';
            candidates++;
        }

    } // end of file parsing

    close_in_filestream(gzipped, gz_fh, txt_fh);
    cand.close();

    if (!header){
        cerr << "Error: Could not find #CHROM header containing sample information\n";
        exit(1);
    }

    cerr << "Records read: " << records << '\n'
         << "  invariant (skipped): " << invariant << '\n'
         << "  skipped, MT / Y: " << skip_chrom << '\n'
         << "  skipped, indel / symbolic / spanning deletion: " << skip_indel << '\n'
         << "  skipped, multiallelic: " << skip_multi << '\n'
         << "Biallelic SNPs: " << snps << '\n'
         << "  skipped, XIX past the PAR (" << PAR_END << "): " << skip_x << '\n'
         << "  skipped, too few fish called (Bear Paw < " << par.min_bp << ", Barabara or Paulina < "
         << par.min_source << ", or a mitotype group empty): " << skip_called << '\n'
         << "  skipped, Bear Paw minor allele count < " << par.min_minor << ": " << skip_minor << '\n'
         << "  scanned: " << scanned << " (" << genic << " of those with |d_pop| >= "
         << (par.min_pop_gene < POP_THRESH[0] ? par.min_pop_gene : POP_THRESH[0])
         << " fall in a protein-coding gene)\n"
         << "  sites added to gene scores (|d_pop| >= " << par.min_pop_gene << ", genic): " << gene_sites << '\n'
         << "  candidates written (|d_pop| >= " << POP_THRESH[0] << ", |d_mito| >= " << MITO_THRESH[0]
         << ", same direction): " << candidates << '\n';

    if (haploid_calls > 0){
        cerr << "Warning: " << haploid_calls << " haploid genotype calls were ignored\n";
    }

    return 0;
}

int
gene_scores(const vector<string> &chrom_order, unordered_map<string, Chrom> &genome,
            const Labelings &labs, const ScanParams &par, vector<Gene*> &all_genes){

    //
    // per gene mean signed d_mito & its rank among the labelings
    //

    const uint nlab = labs.tnp.size();

    for (uint c = 0; c < chrom_order.size(); c++){
        vector<Gene*> &genes = genome[chrom_order[c]].genes;
        for (uint i = 0; i < genes.size(); i++){
            Gene *gene = genes[i];
            all_genes.push_back(gene);

            for (uint gt = 0; gt < GeneSiteType::NGTypes; gt++){
                GeneStat &st = gene->stat[gt];
                if (gene->nsites[gt] < par.min_sites){
                    continue;
                }
                st.eligible = true;
                st.score    = gene->mean(gt, labs.real, nlab);

                uint nge = 0, nle = 0;
                for (uint l = 0; l < nlab; l++){
                    double v = gene->mean(gt, l, nlab);
                    nge += v + epsilon >= st.score ? 1 : 0;
                    nle += v - epsilon <= st.score ? 1 : 0;
                }
                st.p_tnp = (double)nge / nlab;
                st.p_ena = (double)nle / nlab;
            }
        }
    }

    for (uint gt = 0; gt < GeneSiteType::NGTypes; gt++){
        uint n = 0, nm = 0;
        for (uint i = 0; i < all_genes.size(); i++){
            if (all_genes[i]->stat[gt].eligible){
                n++;
                nm += all_genes[i]->is_mitocarta() ? 1 : 0;
            }
        }
        cerr << TYPE_LABELS[gt]  << ": " << n << " genes with >= " << par.min_sites
             << " sites (" << nm << " MitoCarta)\n";
    }

    return 0;
}

int
write_genes(const string &path, const vector<Gene*> &all_genes){

    ofstream fh(path);
    if (!fh.is_open()){
        cerr << "Error: could not write " << path << '\n';
        exit(EXIT_FAILURE);
    }
    fh << "#gene_id\tsymbol\tchrom\tstart\tend\tmitocarta\tregion\tn_sites\tmean_signed_d_mito\tp_TNP\tp_ENA\n";

    for (uint i = 0; i < all_genes.size(); i++){
        Gene *gene = all_genes[i];
        for (uint gt = 0; gt < GeneSiteType::NGTypes; gt++){
            const GeneStat &st = gene->stat[gt];
            if (!st.eligible){
                continue;
            }
            fh << gene->id    << '\t' << (gene->symbol.empty() ? "." : gene->symbol) << '\t'
               << gene->chrom << '\t' << gene->start    << '\t' << gene->end         << '\t'
               << (gene->is_mitocarta() ? "yes" : "no") << '\t' << TYPE_LABELS[gt]   << '\t'
               << gene->nsites[gt] << '\t' << std::fixed      << setprecision(5) 
               << st.score         << '\t' << setprecision(4) << st.p_tnp            << '\t' 
               << st.p_ena         << '\n';
        }
    }
    fh.close();

    return 0;
}

int
write_grid(const string &path, const vector<ulong> &grid_hist, const Labelings &labs){

    //
    // cumulative counts: sites with |d_pop| >= a & |d_mito| >= b, agreeing or not,
    // for the real labels & the mean over every labeling
    //

    const uint nlab = labs.tnp.size();
    const uint L    = NGRID + 1;

    ofstream fh(path);
    if (!fh.is_open()){
        cerr << "Error: could not write " << path << '\n';
        exit(EXIT_FAILURE);
    }
    //
    // p_agree asks whether more sites agree than under shuffled labels, which also
    // rises if the real TNP & ENA fish simply differ more (e.g. relatedness).
    // agree_frac = agree / (agree + disagree) asks only about direction
    //
    fh << "#min_abs_d_pop\tmin_abs_d_mito\tagree\tdisagree\tnull_mean_agree\tnull_mean_disagree"
       << "\tagree_over_null\tp_agree\tagree_frac\tnull_mean_agree_frac\tp_agree_frac\n";
    fh << std::fixed;

    for (uint a = 1; a <= NGRID; a++){
        for (uint b = 1; b <= NGRID; b++){
            vector<double> agree(nlab, 0.0), disagree(nlab, 0.0);
            for (uint l = 0; l < nlab; l++){
                for (uint i = a; i < L; i++){
                    for (uint j = b; j < L; j++){
                        disagree[l] += grid_hist[((l * L + i) * L + j) * 2 + 0];
                        agree[l]    += grid_hist[((l * L + i) * L + j) * 2 + 1];
                    }
                }
            }
            double mean_a = 0.0, mean_d = 0.0, mean_f = 0.0;
            vector<double> frac(nlab, 0.0);
            uint   nge    = 0, nfge = 0, nf = 0;
            for (uint l = 0; l < nlab; l++){
                mean_a += agree[l] / nlab;
                mean_d += disagree[l] / nlab;
                nge    += agree[l] >= agree[labs.real] ? 1 : 0;
                frac[l] = agree[l] + disagree[l] > 0 ? agree[l] / (agree[l] + disagree[l]) : -1.0;
            }
            // labelings with no site in this cell have no fraction
            for (uint l = 0; l < nlab; l++){
                if (frac[l] < 0){
                    continue;
                }
                nf++;
                mean_f += frac[l];
                nfge   += frac[l] + epsilon >= frac[labs.real] ? 1 : 0;
            }
            mean_f = nf > 0 ? mean_f / nf : 0.0;
            double ratio = mean_a > 0 ? agree[labs.real] / mean_a : 0.0;

            fh << setprecision(2) << POP_THRESH[a - 1] << '\t' << MITO_THRESH[b - 1] << '\t'
               << setprecision(0) << agree[labs.real] << '\t' << disagree[labs.real] << '\t'
               << setprecision(1) << mean_a << '\t' << mean_d << '\t'
               << setprecision(3) << ratio << '\t' << setprecision(4) << (double)nge / nlab << '\t';
            if (frac[labs.real] < 0){
                fh << "NA\tNA\tNA\n";
            }
            else {
                fh << frac[labs.real] << '\t' << mean_f << '\t' << (double)nfge / nf << '\n';
            }
        }
    }
    fh.close();

    return 0;
}

int
write_sets(const string &path, vector<Pathway> &pathways, const vector<Gene*> &all_genes,
           const Labelings &labs, const ScanParams &par){

    //
    // pathway mean of the gene scores minus the non-MitoCarta mean,
    // real labels ranked among every labeling
    //

    const uint nlab = labs.tnp.size();

    ofstream fh(path);
    if (!fh.is_open()){
        cerr << "Error: could not write " << path << '\n';
        exit(EXIT_FAILURE);
    }
    fh << "#pathway\thierarchy\tlevel\tregion\tn_genes\tn_genes_positive\tset_mean\tgenome_mean"
       << "\tdiff\tp_TNP\tp_ENA\n";
    fh << std::fixed;

    // add "All MitoCarta" as its own set
    Pathway all_mito("All MitoCarta", "All MitoCarta", 0);
    for (uint i = 0; i < all_genes.size(); i++){
        if (all_genes[i]->is_mitocarta()){
            all_mito.genes.push_back(all_genes[i]);
        }
    }
    vector<Pathway*> sets;
    sets.push_back(&all_mito);
    for (uint p = 0; p < pathways.size(); p++){
        sets.push_back(&pathways[p]);
    }

    uint tested = 0;
    for (uint gt = 0; gt < GeneSiteType::NGTypes; gt++){

        // non-MitoCarta baseline for every labeling
        vector<double> genome(nlab, 0.0);
        uint nbg = 0;
        for (uint i = 0; i < all_genes.size(); i++){
            Gene *gene = all_genes[i];
            if (!gene->stat[gt].eligible || gene->is_mitocarta()){
                continue;
            }
            nbg++;
            for (uint l = 0; l < nlab; l++){
                genome[l] += gene->mean(gt, l, nlab);
            }
        }
        if (nbg == 0){
            continue;
        }
        for (uint l = 0; l < nlab; l++){
            genome[l] /= nbg;
        }

        for (uint s = 0; s < sets.size(); s++){
            Pathway *pw = sets[s];
            vector<Gene*> genes;
            for (uint i = 0; i < pw->genes.size(); i++){
                if (pw->genes[i]->stat[gt].eligible){
                    genes.push_back(pw->genes[i]);
                }
            }
            if (genes.size() < par.min_genes){
                continue;
            }
            tested++;

            vector<double> diff(nlab, 0.0);
            uint npos = 0;
            double set_real = 0.0;
            for (uint l = 0; l < nlab; l++){
                double m = 0.0;
                for (uint i = 0; i < genes.size(); i++){
                    m += genes[i]->mean(gt, l, nlab);
                }
                m      /= genes.size();
                diff[l] = m - genome[l];
                if (l == labs.real){
                    set_real = m;
                }
            }
            for (uint i = 0; i < genes.size(); i++){
                npos += genes[i]->stat[gt].score > 0 ? 1 : 0;
            }

            uint   nge = 0, nle = 0;
            double obs = diff[labs.real];
            for (uint l = 0; l < nlab; l++){
                nge += diff[l] + epsilon >= obs ? 1 : 0;
                nle += diff[l] - epsilon <= obs ? 1 : 0;
            }

            fh << pw->name    << '\t'  << pw->hierarchy << '\t' << pw->level << '\t'     << TYPE_LABELS[gt] << '\t'
               << genes.size() << '\t' << npos << '\t'  << setprecision(5)   << set_real << '\t'
               << genome[labs.real]    << '\t' << obs   << '\t' << setprecision(4)
               << (double)nge / nlab   << '\t' << (double)nle / nlab << '\n';
        }
    }
    fh.close();

    cerr << tested << " gene sets (CDS & gene body) with >= " << par.min_genes << " scored genes\n";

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
    cerr << "Usage: ./claude_calc_gac_afreq_scan -v sites.vcf.gz -a ann.gtf.gz -p pop_map.tsv -m gene_symbols.txt -w pathways.tsv [options]\n"
         << "\n"
         << "Required:\n"
         << "  -v  VCF (biallelic SNPs; invariant records are allowed & skipped), optionally gzipped\n"
         << "  -a  GTF annotation with gene & CDS records\n"
         << "  -p  population map: [sample][ENA|TNP][M|F], tab-delimited\n"
         << "  -m  MitoCarta orthologs: [stickleback gene_id][human symbol], tab-delimited\n"
         << "  -w  MitoPathways table: [MitoPathway][MitoPathways Hierarchy][Genes]\n"
         << "\n"
         << "Optional:\n"
         << "  -o  output prefix [default: afreq_scan]\n"
         << "  -k  min Bear Paw samples called at a site [default: 10]\n"
         << "  -s  min samples called in Barabara & in Paulina at a site [default: 8]\n"
         << "  -r  min copies of the minor allele in Bear Paw [default: 2]\n"
         << "  -d  min |d_pop| for a site to enter the gene scores [default: 0.5]\n"
         << "  -n  min sites for a gene score [default: 5]\n"
         << "  -g  min scored genes for a pathway [default: 5]\n"
         << "  -h  this message\n"
         << "\n"
         << "Outputs:\n"
         << "  <prefix>.candidates.tsv  sites with |d_pop| >= 0.5 & |d_mito| >= 0.25 in the same direction\n"
         << "  <prefix>.grid.tsv        agreeing & disagreeing sites for a grid of thresholds, against the\n"
         << "                           within-sex relabelings of the Bear Paw samples\n"
         << "  <prefix>.genes.tsv       mean signed d_mito per gene (CDS & gene body) with its rank\n"
         << "  <prefix>.sets.tsv        MitoCarta pathways against the non-MitoCarta genes\n";
    exit(1);
}

int main(int argc, char *argv[]){

    string vcf, ann, sym_file, path_file, pop_file, arg, prefix = "afreq_scan";
    ScanParams par;

    // expect at least a 5 arguments
    if (argc < 11){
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
        else if (arg == "-p"){
            pop_file = argv[++i];
        }
        else if (arg == "-m"){
            sym_file = argv[++i];
        }
        else if (arg == "-w"){
            path_file = argv[++i];
        }
        else if (arg == "-o"){
            prefix = argv[++i];
        }
        else if (arg == "-k"){
            par.min_bp = (uint)stoi(argv[++i]);
        }
        else if (arg == "-s"){
            par.min_source = (uint)stoi(argv[++i]);
        }
        else if (arg == "-r"){
            par.min_minor = (uint)stoi(argv[++i]);
        }
        else if (arg == "-d"){
            par.min_pop_gene = std::stod(argv[++i]);
        }
        else if (arg == "-n"){
            par.min_sites = (uint)stoi(argv[++i]);
        }
        else if (arg == "-g"){
            par.min_genes = (uint)stoi(argv[++i]);
        }
        else {
            cerr << "Error: unknown option " << arg << '\n';
            help();
        }
    }
    
    if (vcf.empty() || ann.empty() || pop_file.empty() || sym_file.empty() || path_file.empty()){
        cerr << "Error: -v, -a, -p, -m and -w are all required\n";
        help();
    }
    if (par.min_sites == 0 || par.min_genes < 2 || par.min_pop_gene < 0 || par.min_pop_gene > 1){
        cerr << "Error: -n must be above 0, -g at least 2 & -d between 0 and 1\n";
        exit(EXIT_FAILURE);
    }

    const string inputs[5] = {vcf, ann, pop_file, sym_file, path_file};
    for (uint i = 0; i < 5; i++){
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
    // shuffle bear paw labelings
    //
    Labelings labs;
    shuffle_bear_paw(samples, labs);
    const uint nlab = labs.tnp.size();

    //
    // load the mitocarta genes
    //
    unordered_map<string, string> id_to_symbol;
    unordered_map<string, vector<string>> symbol_to_ids;
    load_gene_symbols(sym_file, id_to_symbol, symbol_to_ids);

    //
    // load pathway info
    //
    vector<Pathway> pathways;
    load_pathways(path_file, pathways, symbol_to_ids);

    //
    // load all the gene objects
    //
    unordered_map<string, Chrom> genome;
    unordered_map<string, Gene*> gene_lookup;
    vector<string> chrom_order;
    parse_annotation(ann, genome, id_to_symbol, nlab, chrom_order, gene_lookup);
    
    // parse the vcf file
    vector<ulong> grid_hist(nlab * (NGRID + 1) * (NGRID + 1) * 2, 0);
    parse_vcf(vcf, samples, sample_index, genome, labs, par, prefix, grid_hist);

    //
    // write output files
    //
    write_grid(prefix + ".grid.tsv", grid_hist, labs);
    vector<Gene*> all_genes;
    gene_scores(chrom_order, genome, labs, par, all_genes);
    write_genes(prefix + ".genes.tsv", all_genes);
    write_sets(prefix + ".sets.tsv", pathways, all_genes, labs, par);

    //
    // clean up
    //
    clean_up(samples, genome);

    return 0;
}