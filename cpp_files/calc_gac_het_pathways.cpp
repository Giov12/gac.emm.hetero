#include <iostream>
#include <fstream>
#include <sstream>
#include <sys/stat.h>
#include <string>
#include <vector>
#include <zlib.h>
#include <iomanip>
#include <random>
#include <cmath>
#include <utility>
#include <algorithm>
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
using std::stoul;
using std::sort;
using std::erfc; // error func()
using std::sqrt;
using std::ceil;
using std::pair;
using std::mt19937_64;
using std::lower_bound;
using std::upper_bound;
using std::unordered_map;
using std::unordered_set;
using std::setprecision;
using std::uniform_int_distribution;

//
// Some custom code tailored towards cacluating average heterozygosity at
// different mitocarta pathways (including different levels) for three populations
// of stickleback (Bear Paw, Barabara, Paulina)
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
const uint   NBINS           = 10;         // callable-site bins for matching randomly selected genes

// for logging and writing
const string TYPE_LABELS[7] = { "cds", "gene_body"};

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
// per-site genotype state of a sample
//
enum SiteState {
    NOT_USED = 0, // missing, haploid call, or male past the XIX PAR
    HOM      = 1,
    HET      = 2
};

//
// create a similar struct as above,
// but design it to genes
//
enum GeneSiteType {
    CDS     = 0,
    BODY    = 1, // exon + intron
    NGTypes = 2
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
// per gene & region statistics filled in after the vcf is read
//
struct GeneStat {
    bool   eligible    = false; // enough callable sites & called samples
    double mean_called = 0.0;   // mean called sites per sample (all 3 pops)
    double delta       = 0.0;   // Ho Bear Paw - max(Ho Paulina, Ho Barabara)
    double genome_rank = 1.0;   // fraction of eligible genes with a delta >= this one
    double p_paulina   = 1.0;   // Mann-Whitney, Bear Paw > Paulina
    double p_barabara  = 1.0;   // Mann-Whitney, Bear Paw > Barabara
    double p           = 1.0;   // max of the two (Bear Paw above both)
    double q           = 1.0;   // BH across eligible MitoCarta genes
    uint   bin         = 0;     // callable-site bin for the nulls
    double ho[Pop::NPops]         = {0.0};
    ulong  pop_het[Pop::NPops]    = {0};  // het calls summed over samples of a pop
    ulong  pop_called[Pop::NPops] = {0};  // called genotypes summed over samples of a pop
    
};

//
// container for holding each output row's data
//
struct Row {
    uint pw;
    uint gt;
    uint neligible;
    uint             n_bp_higher = 0;
    bool                  tested = false;
    double                excess = 0.0;
    double           excess_drop = 0.0;
    double              p_genome = 1.0;
    double              q_genome = 1.0;
    double                p_mito = 1.0;
    double                q_mito = 1.0;
    double             p_paulina = 1.0;
    double            p_barabara = 1.0;
    double                p_drop = 1.0;
    double        null_mito_mean = 0.0;
    double      null_genome_mean = 0.0;
    double sample_ho[Pop::NPops] = {0.0};
    double pooled_ho[Pop::NPops] = {0.0};
    string top_genes;
};

class Sample {
private:
    Pop     _pop;
    SexInfo _sex;
    bool    _in_vcf = false;

public:
    string id;

    Sample(string &id, Pop p, SexInfo s){
        this->id   = id;
        this->_pop = p;
        this->_sex = s;
    }

    ~Sample(){}

    Pop pop(void) const {
        return this->_pop;
    }

    SexInfo sex(void) const {
        return this->_sex;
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
    uint _cds_bases = 0;
    uint _tot_bases = 0;

public:
    string           id;
    string           name;
    string           symbol; // based on human
    string           chrom;
    uint             start;
    uint             end;
    vector<Interval> cds;
    vector<string>   pathways; // mitocarta hierarchy strings
    GeneStat stat[GeneSiteType::NGTypes];

    //
    // each gene will hold counters for each sample
    //
    vector<ulong> het;
    vector<ulong> called;

    Gene (string id_, string name, string chrom, uint start, uint end){
        this->id         = id_;
        this->name       = name;
        this->chrom      = chrom;
        this->start      = start;
        this->end        = end;
        this->_tot_bases = end - start + 1;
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
        if (this->cds.empty()){
            return;
        }
        else if (this->cds.size() == 1){
            // no need to loop
            this->_cds_bases = this->cds[0].end - this->cds[0].start + 1;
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

        // now calculate the coding length
        for (uint i = 0; i < this->cds.size(); i++){
            this->_cds_bases += this->cds[i].end - this->cds[i].start + 1;
        }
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

    void init_counters(const uint nsamples){
        this->het.assign(nsamples * GeneSiteType::NGTypes, 0);
        this->called.assign(nsamples * GeneSiteType::NGTypes, 0);
    }

    uint coding_length(void) const {
        return this->_cds_bases;
    }

    uint type_length(uint gt) const {
        return gt == GeneSiteType::CDS ? this->_cds_bases : this->_tot_bases;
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

    string line, sample_id;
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
        sex       = parts[2][0];

        if (sex != 'M' && sex != 'F'){
            cerr << "Error: Found an invalid Sex entry. Expected M or F in column 3 in pop map."
                 << " Offending line:\n" << line;
            exit(EXIT_FAILURE);
        }
        
        //
        // now determine the population that will be assigned to this sample
        //

        Pop pop;
        if (starts_with(sample_id, BP_PREFIX)){
            pop = Pop::BEAR_PAW;
        }
        else if (starts_with(sample_id, PAULINA_PREFIX)){
            pop = Pop::PAULINA;
        }
        else if (starts_with(sample_id, BARABARA_PREFIX)){
            pop = Pop::BARABARA;
        }
        else {
            other++;
            continue;
        }

        SexInfo s = sex == 'M' ? SexInfo::Male : SexInfo::Female;
        Sample *sample = new Sample(sample_id, pop, s);
        sample_index[sample_id] = samples.size();
        samples.push_back(sample);        
    }

    fh.close();

    if (samples.empty()){
        cerr << "No samples were found in the population map\n";
        exit(EXIT_FAILURE);
    }


    const string pop_labels[3] = {"Bear_Paw", "Paulina", "Barabara"};
    uint counts[Pop::NPops]    = {0};
    for (uint s = 0; s < samples.size(); s++){
        counts[samples[s]->pop()]++;
    }

    cerr << "Loaded " << samples.size() << " samples from " << pop_file
         << " (Bear_Paw " << counts[Pop::BEAR_PAW] << ", Paulina " << counts[Pop::PAULINA]
         << ", Barabara " << counts[Pop::BARABARA] << "; " << other << " other samples ignored)\n";

    for (uint p = 0; p < Pop::NPops; p++){
        if (counts[p] < 2){
            cerr << "Error: need at least 2 samples in " << pop_labels[p] << '\n';
            exit(EXIT_FAILURE);
        }
    }

    return 0;

};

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
link_pathways(const string &path_file, vector<Pathway> &pathways,
              unordered_map<string, vector<string>> &symbol_to_ids,
              unordered_map<string, Gene*> &gene_map){
    //
    // second pass over the pathways to attach the Gene objects
    //

    ifstream fh(path_file);

    if (!fh.is_open()){
        cerr << "Error: Could not open the file " << path_file << '\n';
        exit(1);
    }

    string line;
    vector<string> fields;
    bool header_seen = false;
    uint i           = 0;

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

        Pathway &pw = pathways[i];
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
                auto itr = symbol_to_ids.find(symbol);
                if (itr != symbol_to_ids.end()){
                    for (uint j = 0; j < itr->second.size(); j++){
                        auto gtr = gene_map.find(itr->second[j]);
                        if (gtr != gene_map.end()){
                            pw.genes.push_back(gtr->second);
                            gtr->second->pathways.push_back(pw.hierarchy);
                        }
                    }
                }
            }
            if (next == string::npos){
                break;
            }
            start = next + 1;
        } // end of while
        // move onto the next pathway
        i++;
    } // end of get line

    fh.close();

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
                 unordered_map<string, string> &id_to_symbol, const uint nsamples, 
                 vector<string> &chrom_order, unordered_map<string, Gene*> &gene_map){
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
    unordered_map<string, unordered_map<string, Gene*>> temp;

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

        if (parts[2] == "gene" || parts[2] == "stop_codon" || parts[2] == "CDS"){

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
                g        = new Gene(gene_id, gene_name, chrom, start, end);
                auto itr = id_to_symbol.find(gene_id); 
                if (itr != id_to_symbol.end()){
                    g->symbol = itr->second;
                    g->tag();
                    tagged++;
                }
                temp[chrom][gene_id] = g;
            }
            else if (temp[chrom].find(gene_id) != temp[chrom].end()) {
                    Interval cds{start, end}; // this could be the stop codon as well
                    temp[chrom][gene_id]->add_cds(cds);
            }
            else {
                cerr << "Malformed annotations. CDS or stop_codon came before gene entry. "
                     << "Offending line:\n" << line;
                exit(1);
            }
        } // end of cds/codon parsing
    } // end of parsing

    close_in_filestream(gzipped, gz_fh, txt_fh);

    if (temp.empty()){
        cerr << "No genes were found in " << ann << '\n';
        exit(1);
    }
    else if (tagged != id_to_symbol.size()){
        cerr << "Error: Not every gene_id in the gene list was found in the annotation\n";
        exit(EXIT_FAILURE);
    }
    cerr << "Found all target mitocarta genes\n";

    // move the genes into the genome map
    uint total = 0, unplaced = 0, mito_kept = 0, mito_noncoding = 0;
    for (auto itr = temp.begin(); itr != temp.end(); itr++){
        chrom = itr->first;
        unordered_map<string, Gene*> &genes = itr->second;

        if (chrom == MT || chrom == Y){
            // check for mitocarta genes that will not be added
            unordered_map<string, Gene*> &genes = itr->second;
            for (auto jtr = genes.begin(); jtr != genes.end(); jtr++){
                unplaced += jtr->second->is_mitocarta() ? 1 : 0;
                delete jtr->second; // we won't be returning to this gene
            }
            continue;
        }

        vector<Gene*> &chrom_genes = genome[chrom].genes;
        chrom_genes.reserve(genes.size()); // reserve enough space

        for (auto jtr = genes.begin(); jtr != genes.end(); jtr++){
            if (!jtr->second->is_coding()){
                mito_noncoding += jtr->second->is_mitocarta() ? 1 : 0;
                delete jtr->second; // skip non-coding genes
                continue; // skip non-coding genes
            }
            jtr->second->resolve_cds(); // collapse & merge cds
            jtr->second->init_counters(nsamples);
            chrom_genes.push_back(jtr->second);
            gene_map[jtr->first] = jtr->second;
            mito_kept += jtr->second->is_mitocarta() ? 1 : 0;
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

    cerr << "Loaded " << total << " protein-coding genes ("
         << mito_kept << " MitoCarta)\n";
    if (unplaced > 0){
        cerr << "Warning: " << unplaced << " MitoCarta genes are on MT, or Y & are skipped\n";
    }
    if (mito_noncoding > 0){
        cerr << "Warning: " << mito_noncoding << " MitoCarta genes have no CDS records & are skipped\n";
    }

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
    return c == 'A' || c == 'C' || c == 'G' || c == 'T' || c == 'N' ||
           c == 'a' || c == 'c' || c == 'g' || c == 't' || c == 'n';
}

int
parse_vcf(const string &vcf, vector<Sample *> &samples, const unordered_map<string,uint> &sample_index,
          unordered_map<string, Chrom> &genome){

    //
    // count the heterozygous sites & called positions for every gene (CDS & gene body)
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
    vector<int> col_to_sample;                         // vcf sample column -> popmap index
    vector<char> state(nsamples, SiteState::NOT_USED); // char to use a single byte per entry
    vector<size_t> tabs;                               // hold line indices for each tab to avoid allocating seperate strings
    vector<Gene*> hits;                                // all overlapping genes at pos
    vector<bool> hit_cds;                              // pos is within a cds region in a hit Gene
    string line, curChrom;
    uint   pos, ncol = 0;
    bool   header = false, on_x = false;
    Chrom *chrom  = nullptr;
    vector<string> parts;

    // counters for logging to standard error
    ulong records = 0, used = 0, skip_chrom = 0, skip_indel = 0, skip_multi = 0, genic = 0;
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
                    col_to_sample.assign(ncol - 9, -1);
                    uint unmapped = 0;
                    for (uint i = 9; i < ncol; i++){
                        auto itr = sample_index.find(parts[i]);
                        if (itr == sample_index.end()){
                            cerr << "Warning: VCF sample " << parts[i] << " is not in the popmap. Ignorning..\n";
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

        if (line.compare(0, first_tab, curChrom) != 0){
            curChrom = line.substr(0, first_tab);
            auto itr = genome.find(curChrom);
            chrom    = itr == genome.end() ? nullptr : &genome[curChrom];
            on_x     = curChrom == X;
        }

        if (curChrom == MT || curChrom == Y){
            skip_chrom++;
            continue;
        }

        if (chrom == nullptr){
            continue; // no genes on this chrom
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

        find_genes(pos, chrom, hits, hit_cds);
        if (hits.empty()){
            continue; // intergenic or intronic
        }
        genic++;


        //
        // REF must be a valid nuc. Alt must be '.' (invariant site) or one
        // base (biallelic SNP). Indels, '*' & other non-traditional nucs are skipped
        // so they don't count in the denominator
        //
        set_field_bounds(line, tabs, 3, fs, fe);
        if (fe - fs != 1 || !is_base(line[fs])){
            skip_indel++;
            continue;
        }

        // only process homozygous or biallelic sites
        set_field_bounds(line, tabs, 4, fs, fe);
        uint nalt;
        if (fe - fs == 1 && line[fs] == '.'){
            nalt = 0; // invariant site, every called fish is homozygous REF
        }
        else if (fe - fs == 1 && is_base(line[fs])){
            nalt = 1;
        }
        else if (line.find(',', fs) < fe){
            skip_multi++;
            continue;
        }
        else {
            skip_indel++;
            continue;
        }

        // GT must be the first FORMAT key
        set_field_bounds(line, tabs, 8, fs, fe);
        if (fe - fs < 2 || line[fs] != 'G' || line[fs + 1] != 'T' || (fe - fs > 2 && line[fs + 2] != ':')){
            cerr << "Error: GT is not the first FORMAT key at " << curChrom << ':' << pos << '\n';
            exit(1);
        }

        // are we past the PAR, where females are diploid but males aer haploid?
        bool male_haploid_zone = on_x && pos > PAR_END;

        // first iteration over the samples to get sample specific stats
        for (uint k = 9; k < ncol; k++){

            int s = col_to_sample[k - 9];
            if (s < 0){
                // ignoring extra samples
                continue;
            }

            Sample *sample = samples[s];
            state[s]       = SiteState::NOT_USED; // default

            if (male_haploid_zone && sample->sex() == SexInfo::Male){
                male_x_calls++;
                continue;
            }

            // parse the gt field
            set_field_bounds(line, tabs, k, fs, fe);
            int a1, a2;
            int ploidy = parse_gt(line, fs, fe, a1, a2);

            if (ploidy == -1){
                // this was not an expected entry
                 cerr << "Error: Malformed genotype for " << sample->id << " at "
                     << curChrom << ':' << pos << '\n';
                exit(1);
            }
            if (ploidy == 0){
                continue; // missing
            }
            if (ploidy == 1){
                haploid_calls++; // should not be count in denominator
                continue;
            }
            // edge case for incongruent entry
            if ((uint)a1 > nalt || (uint)a2 > nalt){
                cerr << "Error: Allele index above the number of ALT alleles for "
                     << sample->id << " at " << curChrom << ':' << pos << '\n';
                exit(1);
            }

            state[s] = a1 != a2 ? SiteState::HET : SiteState::HOM;
        } // end of k


        //
        // per-gene tallies: every overlapping gene gets the site
        //
        for (uint h = 0; h < hits.size(); h++){
            Gene *g = hits[h];

            for (uint gr = 0; gr < GeneSiteType::NGTypes; gr++){
                if (gr == GeneSiteType::CDS && !hit_cds[h]){
                    continue; // not in coding region for this gene, so gene body only
                }

                for (uint s = 0; s < nsamples; s++){
                    if (state[s] == SiteState::NOT_USED){
                        continue;
                    }
                    g->called[s * GeneSiteType::NGTypes + gr]++;
                    if (state[s] == SiteState::HET){
                        g->het[s * GeneSiteType::NGTypes + gr]++;
                    }
                }
            }
        }
        used++;
    } // end of file parsing

    close_in_filestream(gzipped, gz_fh, txt_fh);

    if (!header){
        cerr << "Error: Could not find #CHROM header containing sample information\n";
        exit(1);
    }

    cerr << "Records read: " << records << '\n'
         << "  in a protein-coding gene: " << genic << '\n'
         << "  used (SNP or invariant): " << used << '\n'
         << "  skipped, MT / Y: " << skip_chrom << '\n'
         << "  skipped, indel / symbolic / spanning deletion: " << skip_indel << '\n'
         << "  skipped, multiallelic: " << skip_multi << '\n'
         << "Male genotypes ignored past the XIX PAR (" << PAR_END << "): " << male_x_calls << '\n';

    if (haploid_calls > 0){
        cerr << "Warning: " << haploid_calls << " haploid genotype calls were ignored\n";
    }

    return 0;
}

int
benjamini_hochberg(const vector<double> &p, vector<double> &q){

    //
    // BH adjusted p-values
    //

    const uint m = p.size();
    q.assign(m, 1.0);
    if (m == 0){
        return 0;
    }

    vector<uint> order(m);
    for (uint i = 0; i < m; i++){
        order[i] = i;
    }
    sort(order.begin(), order.end(), [&p](uint a, uint b){
        return p[a] < p[b];
    });

    double running = 1.0;
    for (int r = m - 1; r >= 0; r--){
        double val = p[order[r]] * m / (double)(r + 1);
        running    = val < running ? val : running;
        q[order[r]] = running;
    }

    return 0;
}

double
mann_whitney_greater(const vector<double> &x, const vector<double> &y){
    //
    // one-sided Mann-Whitney U test that x tends to be larger than y
    // Normal approximation with the tie & continuity corrections
    //

    if (x.empty() || y.empty()){
        return 1.0; // nothing to compare
    }

    const uint n1 = x.size(), n2 = y.size(), n = n1 + n2;

    vector<pair<double, uint>> all; // value, group (0 = x)
    all.reserve(n);

    for (uint i = 0; i < n1; i++){
        all.push_back({x[i], 0});
    }
    for (uint i = 0; i < n2; i++){
        all.push_back({y[i], 1});
    }

    // sort by value, tie select x
    sort(all.begin(), all.end());

    // average ranks over ties
    double rank_x = 0.0, ties = 0.0;
    uint i = 0;

    while (i < n){
        uint j = i;

        while (j + 1 < n && all[j + 1].first == all[i].first){
            j++;
        }
        double avg = (i + j + 2) / 2.0; // ranks are 1-based
        double   t = j - i + 1;
        ties      += t * t * t - t;
        for (uint k = i; k <= j; k++){
            if (all[k].second == 0){
                rank_x += avg;
            }
        }
        i = j + 1;
    }

    double    u = rank_x - n1 * (n1 + 1) / 2.0;
    double mean = n1 * n2 / 2.0;
    double  var = n1 * n2 / 12.0 * ((n + 1.0) - ties / ((double)n * (n - 1.0)));
    
    if (var <= 0.0){
        return 1.0; // no variance, every value tied
    }

    double z = (u - mean - 0.5) / sqrt(var);
    return 0.5 * erfc(z / sqrt(2.0));

}

int
gene_stats(vector<string> &chrom_order, unordered_map<string, Chrom> &genome,
           const vector<Sample*> &samples, const uint min_sites[GeneSiteType::NGTypes],
           vector<Gene*> &all_genes){
    //
    // Observed het per sample & population for each gene
    // flag any that are bear paw excess, with its
    // genome-wide rank & mitocarta background
    //

    const uint nsamples   = samples.size();
    const double MIN_FRAC = 2.0 / 3.0; // min fraction per pop's callable samples

    // populate all_genes
    for (uint i = 0; i < chrom_order.size(); i++){
        vector<Gene*> &genes = genome[chrom_order[i]].genes;
        for (uint j = 0; j < genes.size(); j++){
            all_genes.push_back(genes[j]);
        }
    }

    // go over the different categories (CDS, gene body)
    for (uint gt = 0; gt < GeneSiteType::NGTypes; gt++){

        vector<double> deltas; // eligible genes genome-wide
        uint neligible = 0, nmito = 0;

        for (uint i = 0; i < all_genes.size(); i++){
            Gene   *gene = all_genes[i];
            GeneStat &st = gene->stat[gt];

            vector<double> ho[Pop::NPops];
            double called_sum = 0.0;

            //
            // sample that can be called past XIX PAR
            //
            bool female_only = gene->chrom == X && gene->start > PAR_END;
            uint possible[Pop::NPops] = {0};

            for (uint s = 0; s < nsamples; s++){
                if (!female_only || samples[s]->sex() == SexInfo::Female){
                    possible[(uint)samples[s]->pop()]++;
                }
            }

            // go over each sample & tally heterozygosity 
            for (uint s = 0; s < nsamples; s++){
                ulong het    = gene->het[s * GeneSiteType::NGTypes + gt];
                ulong called = gene->called[s * GeneSiteType::NGTypes + gt];
                uint p       = (uint)samples[s]->pop();

                called_sum       += called;
                st.pop_het[p]    += het;
                st.pop_called[p] += called;

                if (called > 0){
                    ho[p].push_back((double)het / (double)called);
                }
            }

            uint ncallable = possible[Pop::BEAR_PAW] + possible[Pop::PAULINA] + possible[Pop::BARABARA];
            st.mean_called = ncallable > 0 ? called_sum / (double)ncallable : 0.0;
            st.eligible    = st.mean_called >= min_sites[gt];

            for (uint p = 0; p < Pop::NPops; p++){
                if (possible[p] < 2 || ho[p].size() < ceil(MIN_FRAC * possible[p] - 1e-9)){
                    st.eligible = false;
                }
                double sum = 0.0;
                for (uint k = 0; k < ho[p].size(); k++){
                    sum += ho[p][k];
                }
                st.ho[p] = ho[p].empty() ? 0.0 : sum / (double)ho[p].size();
            }

            // take the difference from the highest other population
            double other = st.ho[Pop::PAULINA] > st.ho[Pop::BARABARA] ? st.ho[Pop::PAULINA] : st.ho[Pop::BARABARA];
            st.delta     = st.ho[Pop::BEAR_PAW] - other;

            if (!st.eligible){
                continue;
            }

            neligible++;
            deltas.push_back(st.delta);

            if (gene->is_mitocarta()){
                nmito++;
                st.p_paulina  = mann_whitney_greater(ho[Pop::BEAR_PAW], ho[Pop::PAULINA]);
                st.p_barabara = mann_whitney_greater(ho[Pop::BEAR_PAW], ho[Pop::BARABARA]);
                st.p          = st.p_paulina > st.p_barabara ? st.p_paulina : st.p_barabara;
            }
        } // end of calulating het across all genes

        //
        // now do the genome-wide ranking for Bear Paw excess
        //
        sort(deltas.begin(), deltas.end());
        for (uint i = 0; i < all_genes.size(); i++){
            GeneStat &st = all_genes[i]->stat[gt];
            if (!st.eligible){
                continue;
            }
            // lower bound returns the first ptr to an element where >= is true
            auto       itr = lower_bound(deltas.begin(), deltas.end(), st.delta);
            st.genome_rank = (double)(deltas.end() - itr) / (double)deltas.size();
        }

        //
        // BH across the eligible MitoCarta genes
        //
        vector<double> pvals, qvals;
        vector<Gene*>  tested;
        for (uint i = 0; i < all_genes.size(); i++){
            Gene *gene = all_genes[i];
            if (gene->is_mitocarta() && gene->stat[gt].eligible){
                pvals.push_back(gene->stat[gt].p);
                tested.push_back(gene);
            }
        }

        benjamini_hochberg(pvals, qvals);
        for (uint i = 0; i < tested.size(); i++){
            tested[i]->stat[gt].q = qvals[i];
        }

        //
        // callable-site bins (quantiles over the eligible genes) for the matched genes
        //
        vector<double> called_vals;
        for (uint i = 0; i < all_genes.size(); i++){
            if (all_genes[i]->stat[gt].eligible){
                called_vals.push_back(all_genes[i]->stat[gt].mean_called);
            }
        }

        if (called_vals.empty()){
            cerr << "Error: no eligible genes for " << TYPE_LABELS[gt] << ". Check the VCF & the -c / -b cut offs\n";
            exit(EXIT_FAILURE);
        }        

        // sort by smallest to largest
        sort(called_vals.begin(), called_vals.end());
        vector<double> edges;

        const uint nbins = called_vals.size();
        for (uint b = 1; b < NBINS; b++){
            edges.push_back(called_vals[(nbins * b) / NBINS]);
        }

        for (uint i = 0; i < all_genes.size(); i++){
            GeneStat &st = all_genes[i]->stat[gt];
            if (st.eligible){
                // last idx where <= hold true
                st.bin = upper_bound(edges.begin(), edges.end(), st.mean_called) - edges.begin();
            }
        }

        cerr << TYPE_LABELS[gt] << ": " << neligible << " eligible protein-coding genes ("
             << nmito << " MitoCarta) with >= " << min_sites[gt]
             << " called sites per sample & >= 2/3 of the callable sample in each population\n";
    } // end of gt-loop

    return 0;
}

double
pathway_excess(const vector<Gene*> &genes, uint gt, double ho[Pop::NPops]){

    //
    // pooled Ho per population (all het calls / all called genotypes over the
    // genes & samples) & the Bear Paw excess over the higher of the other two
    //

    double het[Pop::NPops]    = {0.0};
    double called[Pop::NPops] = {0.0};

    for (uint i = 0; i < genes.size(); i++){
        const GeneStat &st = genes[i]->stat[gt];
        for (uint p = 0; p < Pop::NPops; p++){
            het[p]    += st.pop_het[p];
            called[p] += st.pop_called[p];
        }
    }
    for (uint p = 0; p < Pop::NPops; p++){
        ho[p] = called[p] > 0 ? het[p] / called[p] : 0.0;
    }
    double other = ho[Pop::PAULINA] > ho[Pop::BARABARA] ? ho[Pop::PAULINA] : ho[Pop::BARABARA];

    return ho[Pop::BEAR_PAW] - other;
}

int
draw_matched(const vector<Gene*> &genes, uint gt, const vector<vector<Gene*>> &pool_bins,
             const vector<Gene*> &pool_all, std::mt19937_64 &rng, vector<Gene*> &draw){
    //
    // select one random gene set that matches the size of genes
    // for each pathway gene, select a different random gene from
    // a bin with similar callable-sites (counts)
    //

    draw.clear();

    for (uint i = 0; i < genes.size(); i++){
        uint b = genes[i]->stat[gt].bin; // bin must have at least 5 genes
        const vector<Gene*> &pool = pool_bins[b].size() >= 5 ? pool_bins[b] : pool_all; // must be const
        uniform_int_distribution<size_t> pick(0, pool.size() - 1);

        Gene *gene = pool[pick(rng)];
        uint tries = 0;
        // try to get 50 un-used genes
        while (find(draw.begin(), draw.end(), gene) != draw.end() && tries < 50){
            gene = pool[pick(rng)];
            tries++;
        }
        draw.push_back(gene);

    }

    return 0;
}

int
pathway_stats(vector<Pathway> &pathways, vector<Gene*> &all_genes, const vector<Sample*> &samples, 
              vector<Row> &rows, uint min_genes, uint ndraws, ulong seed){
    //
    // examine heterozygosity at each pathway and write the results
    //

    const uint nsamples = samples.size();
    mt19937_64 rng(seed);
   
    for (uint gt = 0; gt < GeneSiteType::NGTypes; gt++){

        //
        // create some bins of random genes to pool from
        //
        vector<vector<Gene*>> genome_bins(NBINS);
        vector<vector<Gene*>> mito_bins(NBINS);
        vector<Gene*> genome_all;
        vector<Gene*> mito_all;

        for (uint i = 0; i < all_genes.size(); i++){
            Gene *gene = all_genes[i];
            if (!gene->stat[gt].eligible){
                continue;
            }
            if (gene->is_mitocarta()){
                mito_bins[gene->stat[gt].bin].push_back(gene);
                mito_all.push_back(gene);
            }
            else {
                genome_bins[gene->stat[gt].bin].push_back(gene);
                genome_all.push_back(gene);
            }
        }

        uint ntested = 0; // for logging

        for (uint p = 0; p < pathways.size(); p++){
            Pathway &pw = pathways[p];
            Row row;
            row.pw = p;
            row.gt = gt;

            // eligible genes
            vector<Gene*> genes;
            unordered_set<Gene*> seen;
            for (uint i = 0; i < pw.genes.size(); i++){
                Gene *gene = pw.genes[i];
                if (gene->stat[gt].eligible && seen.count(gene) == 0){
                    seen.insert(gene);
                    genes.push_back(gene);
                }
            }
            row.neligible = genes.size();

            if (genes.size() < min_genes || genome_all.size() < genes.size() || mito_all.size() < genes.size()){
                rows.push_back(row);
                continue;
            }
            row.tested = true;
            ntested++;

            //
            // test each sample individually
            //
            vector<double> ho[Pop::NPops];
            for (uint s = 0; s < nsamples; s++){
                double    het = 0.0;
                double called = 0.0;
                for (uint i = 0; i < genes.size(); i++){
                    het    += genes[i]->het[s * GeneSiteType::NGTypes + gt];
                    called += genes[i]->called[s * GeneSiteType::NGTypes + gt];
                }
                if (called > 0){
                    ho[samples[s]->pop()].push_back(het / called);
                }
            }

            //
            // get pop average
            //
            for (uint i = 0; i < Pop::NPops; i++){
                double sum = 0.0;
                for (uint j = 0; j < ho[i].size(); j++){
                    sum += ho[i][j];
                }
                row.sample_ho[i] = ho[i].empty() ? 0.0 : sum / (double)ho[i].size();
            }

            //
            // test it across the other two populations
            //
            row.p_paulina  = mann_whitney_greater(ho[Pop::BEAR_PAW], ho[Pop::PAULINA]);
            row.p_barabara = mann_whitney_greater(ho[Pop::BEAR_PAW], ho[Pop::BARABARA]);

            //
            // rank the genes to see where the elevated levels are coming from
            //
            vector<Gene*> ranked = genes;
            sort(ranked.begin(), ranked.end(), [gt](const Gene *a, const Gene *b){
                return a->stat[gt].delta > b->stat[gt].delta;
            });
            for (uint i = 0; i < ranked.size(); i++){
                if (ranked[i]->stat[gt].delta > 0){
                    row.n_bp_higher++;
                }
            }

            //
            // get the top 5 genes that have more heterozygous sites in bear paw
            // compared to the other two
            //
            std::ostringstream top;
            top << setprecision(3);
            for (uint i = 0; i < ranked.size() && i < 5; i++){
                if (i > 0){
                    top << ',';
                }
                top << ranked[i]->label() << ':' << ranked[i]->stat[gt].delta;
            }
            row.top_genes = top.str();

            //
            // determine if the signal is driven by the top genes or overall genes
            //
            vector<Gene*> dropped(ranked.begin() + 1, ranked.end());
            double tmp[Pop::NPops];
            row.excess      = pathway_excess(genes, gt, row.pooled_ho);
            row.excess_drop = pathway_excess(dropped, gt, tmp);

            //
            // test against a randomly selected background
            //
            vector<Gene*> draw;
            uint     ge_gnm = 0;
            uint    ge_mito = 0;
            uint    ge_drop = 0;
            double  sum_gnm = 0.0;
            double sum_mito = 0.0;

            for (uint d = 0; d < ndraws; d++){
                draw_matched(genes, gt, genome_bins, genome_all, rng, draw);
                double e = pathway_excess(draw, gt, tmp);
                sum_gnm += e;
                ge_gnm  += e >= row.excess ? 1 : 0;

                draw_matched(genes, gt, mito_bins, mito_all, rng, draw);
                e         = pathway_excess(draw, gt, tmp);
                sum_mito += e;
                ge_mito  += e >= row.excess ? 1 : 0;

                draw_matched(dropped, gt, genome_bins, genome_all, rng, draw);
                e        = pathway_excess(draw, gt, tmp);
                ge_drop += e >= row.excess_drop ? 1 : 0;
            }

            row.null_genome_mean = sum_gnm  / ndraws;
            row.null_mito_mean   = sum_mito / ndraws;
            row.p_genome         = (ge_gnm + 1.0)   / (ndraws + 1.0);
            row.p_mito           = (ge_mito + 1.0)  / (ndraws + 1.0);
            row.p_drop           = (ge_drop + 1.0)  / (ndraws + 1.0);
            rows.push_back(row);
        } // end of p

        cerr << TYPE_LABELS[gt] << ": " << ntested << " pathways with >= " << min_genes
             << " eligible genes tested against " << ndraws << " matched random gene sets\n";
    } // end of gt

    //
    // correct for multiple testing with each type & pathway level
    //

    for (uint gt = 0; gt < GeneSiteType::NGTypes; gt++){
        for (uint level = 1; level < 16; level++){
            vector<double> pg, pm, qg, qm; // p & q values for genome & mito
            vector<uint>   idx;
            for (uint r = 0; r < rows.size(); r++){
                if (rows[r].gt == gt && rows[r].tested && pathways[rows[r].pw].level == level){
                    pg.push_back(rows[r].p_genome);
                    pm.push_back(rows[r].p_mito);
                    idx.push_back(r);
                }
            }
            benjamini_hochberg(pg, qg);
            benjamini_hochberg(pm, qm);
            for (uint i = 0; i < idx.size(); i++){
                rows[idx[i]].q_genome = qg[i];
                rows[idx[i]].q_mito   = qm[i];
            }
        }
    }

    return 0;
}

int
eligible_pathway_genes(const Pathway &pw, const uint gt, vector<Gene*> &genes){
    
    //
    // create a set of eligible genes extracted from this pathway
    //
    genes.clear();
    
    // most pathways are pretty short, so a vector should be faster on average
    for (uint i = 0; i < pw.genes.size(); i++){
        Gene *gene = pw.genes[i];
        if (gene->stat[gt].eligible && find(genes.begin(), genes.end(), gene) == genes.end()){
            genes.push_back(gene);
        }
    }

    return genes.size();
}

int
sample_pooled(const vector<Gene*> &genes, const uint gt, const uint nsamples, vector<double> &het, vector<double> &called){

    //
    // concatenate these set of genes
    // Per sample sum of het calls & called genotypes
    //

    het.assign(nsamples, 0.0);
    called.assign(nsamples, 0.0);

    for (uint i = 0; i < genes.size(); i++){
        for (uint s = 0; s < nsamples; s++){
            het[s]    += genes[i]->het[s * GeneSiteType::NGTypes + gt];
            called[s] += genes[i]->called[s * GeneSiteType::NGTypes + gt];
        }
    }

    return 0;
}

int
sample_background(const vector<Gene*> &all_genes, const uint gt, const uint nsamples, const bool mito_only, vector<double> &ho){

    //
    // per sample pooled Ho over every eligible gene (genome-wide) or every mitocarta gene
    //

    vector<Gene*> genes;
    for (uint i = 0; i < all_genes.size(); i++){
        Gene *gene = all_genes[i];
        if (gene->stat[gt].eligible && (!mito_only || gene->is_mitocarta())){
            genes.push_back(gene);
        }
    }

    vector<double> het, called;
    sample_pooled(genes, gt, nsamples, het, called);

    ho.assign(nsamples, -1.0); // -1 == no called sites
    for (uint s = 0; s < nsamples; s++){
        if (called[s] > 0){
            ho[s] = het[s] / called[s];
        }
    }

    return 0;
}

int
write_pathway_sample(const string &path, vector<Pathway> &pathways, vector<Gene*> &all_genes,
                   const vector<Sample*> &samples, uint min_genes, const int num_sets, ulong seed){
    //
    // helper function to write stats regarding concatenated pathways.
    // For every tested pathway & sample, the het calls
    // & called genotypes summed over the pathway's eligible genes, 
    // genome-wide & MitoCarta-wide pooled Ho, & a per sample matched null.
    //

    if (num_sets == -1){
        return 1; // nothing to do
    }

    const uint nsamples = samples.size();
    mt19937_64 rng(seed + 1); // add one to make this distribution different from the main analysis

    ofstream fh(path);
    if (!fh.is_open()){
        cerr << "Error: Unable to write " << path << '\n';
        exit(1);
    }
    fh << setprecision(6);

    fh << "#Type\tlevel\tpathway\thierarchy\tn_eligible\tsample\tpop\tsex\thet\tcalled\tHo"
       << "\tgenome_Ho\tmito_Ho\tHo_rel_genome\tHo_rel_mito\tnull_mean_Ho\tHo_rel_null\tp_sample_null\n";

    ulong nrows = 0;

    for (uint gt = 0; gt < GeneSiteType::NGTypes; gt++){

        vector<double> genome_ho, mito_ho;
        sample_background(all_genes, gt, nsamples, false, genome_ho);
        sample_background(all_genes, gt, nsamples, true, mito_ho);

        // create the non-Mitocarta null pools
        vector<vector<Gene*>> bins(NBINS);
        vector<Gene*> pool;

        for (uint i = 0; i < all_genes.size(); i++){
            Gene *gene = all_genes[i];
            if (gene->stat[gt].eligible && !gene->is_mitocarta()){
                bins[gene->stat[gt].bin].push_back(gene);
                pool.push_back(gene);
            }
        }

        uint ntested = 0;
        for (uint w = 0; w < pathways.size(); w++){
            const Pathway &pw = pathways[w];

            vector<Gene*> genes;
            eligible_pathway_genes(pw, gt, genes);

            if (genes.size() < min_genes || pool.size() < genes.size()){
                continue;
            }
            ntested++;

            vector<double> het, called;
            sample_pooled(genes, gt, nsamples, het, called);

            //
            // per sample nulls
            //
            vector<double> null_sum(nsamples, 0.0);
            vector<uint>   null_n(nsamples, 0), null_ge(nsamples, 0);
            vector<double> dhet, dcalled;
            vector<Gene*>  draw;

            for (uint n = 0; n < num_sets; n++){
                draw_matched(genes, gt, bins, pool, rng, draw);
                sample_pooled(draw, gt, nsamples, dhet, dcalled);

                for (uint s = 0; s < nsamples; s++){
                    if (called[s] == 0 || dcalled[s] == 0){
                        continue;
                    }
                    double e     = dhet[s] / dcalled[s];
                    null_sum[s] += e;
                    null_ge[s]  += e >= het[s] / called[s] ? 1 : 0;
                    null_n[s]++;

                }
            } // end of n

            const string pop_labels[3] = {"Bear_Paw", "Paulina", "Barabara"};

            for (uint s = 0; s < nsamples; s++){
                fh << TYPE_LABELS[gt]      << '\t' << pw.level       << '\t' << pw.name << '\t' << pw.hierarchy
                   << '\t' << genes.size() << '\t' << samples[s]->id << '\t' << pop_labels[samples[s]->pop()]
                   << '\t' << (samples[s]->sex() == SexInfo::Male ? 'M' : 'F')
                   << '\t' << (ulong)het[s] << '\t' << (ulong)called[s];

                if (called[s] == 0){
                    fh << "\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tNA\n";
                    nrows++;
                    continue;
                }

                double ho = het[s] / called[s];
                fh << '\t' << ho;

                if (genome_ho[s] >= 0){
                    fh << '\t' << genome_ho[s]; 
                }
                else{
                    fh << "\tNA"; 
                }
                if (mito_ho[s] >= 0){
                    fh << '\t' << mito_ho[s];
                }
                else {
                    fh << "\tNA"; 
                }
                if (genome_ho[s] > 0){
                    fh << '\t' << ho / genome_ho[s]; 
                }
                else{
                    fh << "\tNA";
                }
                if (mito_ho[s] > 0){
                    fh << '\t' << ho / mito_ho[s];
                }
                else {
                    fh << "\tNA";
                }

                if (null_n[s] == 0){
                    fh << "\tNA\tNA\tNA\n";
                }
                else {
                    double nm = null_sum[s] / null_n[s];
                    fh << '\t' << nm;
                    if (nm > 0){ fh << '\t' << ho / nm; } else { fh << "\tNA"; }
                    fh << '\t' << (null_ge[s] + 1.0) / (null_n[s] + 1.0) << '\n';
                }
                nrows++;
            }
        } // end of w

        cerr << TYPE_LABELS[gt] << ": per sample Ho for " << ntested << " concatenated pathways, "
             << num_sets << " matched random gene sets each\n";
    } // end of gt

    fh.close();

    cerr << "Wrote " << nrows << " per fish pathway rows to " << path << '\n';

    return 0;
}
int
write_rows(const string &outname, vector<Row> &rows, vector<Pathway> &pathways){
    //
    // helper function to write each row
    //

    ofstream fh(outname);
    if (!fh.is_open()){
        cerr << "Error: Unable to write " << outname << '\n';
        exit(1);
    }
    fh << setprecision(6);

    fh << "#Type\tlevel\tpathway\thierarchy\tn_symbols\tn_genes\tn_eligible\tstatus"
       << "\tHo_Bear_Paw\tHo_Paulina\tHo_Barabara"
       << "\tpooled_Ho_Bear_Paw\tpooled_Ho_Paulina\tpooled_Ho_Barabara"
       << "\tbp_excess\tnull_genome_mean\tp_genome\tq_genome\tnull_mito_mean\tp_mito\tq_mito"
       << "\tp_sample_vs_Paulina\tp_sample_vs_Barabara\tn_genes_bp_higher\ttop_genes"
       << "\tbp_excess_drop_top\tp_genome_drop_top\n";

    for (uint gt = 0; gt < GeneSiteType::NGTypes; gt++){
        for (uint r = 0; r < rows.size(); r++){
            const Row &row = rows[r];
            if (row.gt != gt){
                continue;
            }
            const Pathway &pw = pathways[row.pw];

            // distinct genes for the n_genes column
            unordered_set<Gene*> uniq(pw.genes.begin(), pw.genes.end());

            fh << TYPE_LABELS[gt]      << '\t' << pw.level    << '\t' << pw.name        
               << '\t' << pw.hierarchy << '\t' << pw.nsymbols << '\t' << uniq.size() 
               << '\t' << row.neligible;

            if (!row.tested){
                fh << "\ttoo_few_genes"; // fill the rest of the rows
                for (uint k = 0; k < 18; k++){
                    fh << "\tNA";
                }
                fh << "\tNA\n";
                continue;
            }

            fh << "\ttested";
            for (uint p = 0; p < Pop::NPops; p++){
                fh << '\t' << row.sample_ho[p];
            }
            for (uint p = 0; p < Pop::NPops; p++){
                fh << '\t' << row.pooled_ho[p];
            }
            fh << '\t' << row.excess
               << '\t' << row.null_genome_mean << '\t' << row.p_genome << '\t' << row.q_genome
               << '\t' << row.null_mito_mean   << '\t' << row.p_mito   << '\t' << row.q_mito
               << '\t' << row.p_paulina        << '\t' << row.p_barabara
               << '\t' << row.n_bp_higher      << '\t' << row.top_genes
               << '\t' << row.excess_drop      << '\t' << row.p_drop 
               << '\n';
        } // end of r
    } // end of gt

    fh.close();

    return 0;
}

int
write_gene_hits(const string &path, vector<Gene*> &all_genes){

    //
    // only the MitoCarta genes where Bear Paw is higher than both populations
    //

    //
    // create some constants for filtering
    //
    const uint   MIN_BP_HET = 3;          // Bear Paw het calls (summed over fish) for a gene hit
    const double Q_CUT      = 0.05;       // BH cut off for gene hits
    const double GENOME_TOP = 0.05;       // gene hit must be in the top 5% of Bear Paw excess genome-wide

    ofstream fh(path);
    if (!fh.is_open()){
        cerr << "Error: Unable to write " << path << '\n';
        exit(1);
    }
    fh << setprecision(6);

    fh << "#Type\tgene_id\tsymbol\tchrom\tstart\tend\ttype_bp\tmean_called_per_sample"
       << "\tHo_Bear_Paw\tHo_Paulina\tHo_Barabara\tbp_excess\tgenome_rank"
       << "\tp_vs_Paulina\tp_vs_Barabara\tp\tq\tbp_het_calls\tpathways\n";

    for (uint gt = 0; gt < GeneSiteType::NGTypes; gt++){
        uint tested = 0;
        uint   hits = 0;
        for (uint i = 0; i < all_genes.size(); i++){
            Gene         *gene = all_genes[i];
            const GeneStat &st = gene->stat[gt];
            if (!gene->is_mitocarta() || !st.eligible){
                continue;
            }
            tested++;

            if (st.delta <= 0 || st.q >= Q_CUT || st.genome_rank > GENOME_TOP ||
                st.pop_het[Pop::BEAR_PAW] < MIN_BP_HET){
                continue;
            }
            hits++;

            fh << TYPE_LABELS[gt]     << '\t' << gene->id  << '\t' << gene->label() << '\t' << gene->chrom
               << '\t' << gene->start << '\t' << gene->end << '\t' << gene->type_length(gt)
               << '\t' << st.mean_called;

            for (uint p = 0; p < Pop::NPops; p++){
                fh << '\t' << st.ho[p];
            }

            fh << '\t' << st.delta      << '\t' << st.genome_rank << '\t' << st.p_paulina 
               << '\t' << st.p_barabara << '\t' << st.p           << '\t' << st.q
               << '\t' << st.pop_het[Pop::BEAR_PAW]               << '\t';

            if (gene->pathways.empty()){
                fh << "NA";
            }
            for (uint k = 0; k < gene->pathways.size(); k++){
                if (k > 0){
                    fh << " | ";
                }
                fh << gene->pathways[k];
            }
            fh << '\n';
        }
        cerr << TYPE_LABELS[gt] << ": " << hits << " of " << tested
             << " eligible MitoCarta genes have higher Ho in Bear Paw than both populations"
             << " (q < " << Q_CUT << ", top " << GENOME_TOP * 100 << "% genome-wide)\n";
    }

    fh.close();
    return 0;
}

int
write_sample_ho(const string &filename, vector<Gene*> &all_genes, const vector<Sample*> &samples){

    //
    // per sample Ho for every MitoCarta gene (CDS & gene body)
    // for later visualization via box plots
    //

    ofstream fh(filename);
    if (!fh.is_open()){
        cerr << "Error: Unable to write " << filename << '\n';
        exit(1);
    }
    const string pop_labels[3] = {"Bear_Paw", "Paulina", "Barabara"};

    fh << setprecision(6);
    fh << "#Type\tgene_id\tsymbol\tchrom\tstart\tend\ttype_bp\teligible"
       << "\tsample\tpop\tsex\thet\tcalled\tHo\n";

    const uint nsamples = samples.size();
    ulong nrows = 0;
    uint ngenes = 0;

    for (uint gt = 0; gt < GeneSiteType::NGTypes; gt++){
        for (uint i = 0; i < all_genes.size(); i++){
            Gene *gene = all_genes[i];
            if (!gene->is_mitocarta()){
                continue;
            }
            ngenes += gt == GeneSiteType::CDS ? 1 : 0;

            for (uint s = 0; s < nsamples; s++){
                ulong het    = gene->het[s * GeneSiteType::NGTypes + gt];
                ulong called = gene->called[s * GeneSiteType::NGTypes + gt];

                fh << TYPE_LABELS[gt]     << '\t' << gene->id  << '\t' << gene->label() << '\t' << gene->chrom
                   << '\t' << gene->start << '\t' << gene->end << '\t' << gene->type_length(gt)
                   << '\t' << (gene->stat[gt].eligible ? "yes" : "no")
                   << '\t' << samples[s]->id << '\t' << pop_labels[samples[s]->pop()]
                   << '\t' << (samples[s]->sex() == SexInfo::Male ? 'M' : 'F')
                   << '\t' << het << '\t' << called << '\t';

                if (called > 0){
                    fh << (double)het / (double)called;
                }
                else {
                    fh << "NA";
                }
                fh << '\n';
                nrows++;
            }
        }
    }

    fh.close();

    cerr << "Wrote per sample Ho for " << ngenes << " MitoCarta genes (" << nrows << " rows) to " << filename << '\n';

    return 0;
}

int
write_pop_means(const string &filename, vector<Gene*> &all_genes){

    //
    // background Ho of each population
    // mean_gene_Ho is the mean over eligible genes of the gene's Ho (itself
    // the mean of per sample Ho), so it is on the same scale as the boxes.
    // pooled_Ho is all het calls / all called genotypes. Done over all
    // eligible protein-coding genes (genome) & eligible MitoCarta genes (mitocarta)
    //

    ofstream fh(filename);
    if (!fh.is_open()){
        cerr << "Error: Unable to write " << filename << '\n';
        exit(1);
    }
    const string pop_labels[3] = {"Bear_Paw", "Paulina", "Barabara"};
    const string     scopes[2] = {"genome", "mitocarta"};

    fh << setprecision(6);
    fh << "#Type\tscope\tpop\tmean_gene_Ho\tpooled_Ho\tn_genes\n";

    

    for (uint gt = 0; gt < GeneSiteType::NGTypes; gt++){
        for (uint sc = 0; sc < 2; sc++){

            double sum_ho[Pop::NPops] = {0.0};
            double het[Pop::NPops]    = {0.0};
            double called[Pop::NPops] = {0.0};
            uint   n = 0;

            for (uint i = 0; i < all_genes.size(); i++){
                Gene         *gene = all_genes[i];
                const GeneStat &st = gene->stat[gt];
                if (!st.eligible || (sc == 1 && !gene->is_mitocarta())){
                    continue;
                }
                n++;
                for (uint p = 0; p < Pop::NPops; p++){
                    sum_ho[p] += st.ho[p];
                    het[p]    += st.pop_het[p];
                    called[p] += st.pop_called[p];
                }
            }

            for (uint p = 0; p < Pop::NPops; p++){
                fh << TYPE_LABELS[gt] << '\t' << scopes[sc] << '\t' << pop_labels[p] << '\t';
                if (n == 0){
                    fh << "NA\tNA\t0\n";
                    continue;
                }
                fh << sum_ho[p] / n << '\t' << (called[p] > 0 ? het[p] / called[p] : 0.0) << '\t' << n << '\n';
            }
        }
    }

    fh.close();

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
    cerr << "Usage: ./calc_gac_het_pathways -v sites.vcf.gz -a ann.gtf.gz -p pop_map.tsv -m gene_symbols.txt -w pathways.tsv [options]\n"
         << "\n"
         << "Required:\n"
         << "  -v  all-sites VCF (invariant + biallelic SNP records), prefiltered, optionally gzipped\n"
         << "  -a  GTF annotation with gene & CDS records\n"
         << "  -p  population map: [sample][ENA|TNP][M|F], tab-delimited\n"
         << "  -m  MitoCarta orthologs: [stickleback gene_id][human symbol], tab-delimited\n"
         << "  -w  MitoPathways table: [MitoPathway][MitoPathways Hierarchy][Genes]\n"
         << "\n"
         << "Optional:\n"
         << "  -o  output prefix [default: gac_het_pathways]\n"
         << "  -c  min called sites per sample (mean) for a gene's CDS [default: 100]\n"
         << "  -b  min called sites per sample (mean) for a gene body [default: 500]\n"
         << "  -g  min eligible genes for a pathway to be tested [default: 10]\n"
         << "  -n  random gene sets drawn for each p-value calculation (genome-wide & mitocarta-wide) [default: 10000]\n"
         << "  -x  random seed [default: 1234]\n"
         << "  -f  also write per sample Ho of the concatenated pathways, with this many\n"
         << "      random gene sets per pathway for the per sample null (0 = no null) [default: off]\n"
         << "  -h  this message\n"
         << "\n"
         << "Outputs:\n"
         << "  <prefix>.pathways.tsv   every pathway, CDS & gene body: Ho per population, Bear Paw excess,\n"
         << "                          matched-null p & BH q (within each pathway level)\n"
         << "  <prefix>.gene_hits.tsv  only MitoCarta genes with higher Ho in Bear Paw than both populations\n";
    exit(1);
}

int main(int argc, char *argv[]){

    string vcf, ann, sym_file, path_file, pop_file, arg, prefix = "gac_het_pathways";
    uint   min_sites[GeneSiteType::NGTypes] = {100, 500};
    uint   min_genes = 10, ndraws = 10000;
    ulong  seed      = 1234;
    int    num_sets  = -1; // number of random non-mitocarta gene sets to compute a sample's null Ho
    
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
        else if (arg == "-c"){
            min_sites[GeneSiteType::CDS] = (uint)stoi(argv[++i]);
        }
        else if (arg == "-b"){
            min_sites[GeneSiteType::BODY] = (uint)stoi(argv[++i]);
        }
        else if (arg == "-g"){
            min_genes = (uint)stoi(argv[++i]);
        }
        else if (arg == "-n"){
            ndraws = (uint)stoi(argv[++i]);
        }
        else if (arg == "-x"){
            seed = std::stoul(argv[++i]);
        }
        else if (arg == "-f"){
            num_sets = stoi(argv[++i]);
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
    if (ndraws == 0 || min_genes < 2){
        cerr << "Error: -n must be above 0 & -g at least 2\n";
        exit(EXIT_FAILURE);
    }
    if (num_sets < -1){
        cerr << "Error: -f must be greater or equal to 0\n";
        exit(EXIT_FAILURE);
    }

    // ensure the necessary input files exist
    const string inputs[5] = {vcf, ann, pop_file, sym_file, path_file};
    for (uint i = 0; i < 5; i++){
        if (!file_exists(inputs[i])){
            cerr << "Unable to find " << inputs[i] << '\n';
            exit(1);
        }
    }

    //
    // samples, MitoCarta genes & pathways
    //
    vector<Sample*> samples;
    unordered_map<string, uint> sample_index;
    parse_popmap(pop_file, samples, sample_index);

    unordered_map<string, string> id_to_symbol;
    unordered_map<string, vector<string>> symbol_to_ids;
    load_gene_symbols(sym_file, id_to_symbol, symbol_to_ids);

    vector<Pathway> pathways;
    load_pathways(path_file, pathways, symbol_to_ids);

   //
    // genes & the vcf
    //
    unordered_map<string, Chrom> genome;
    unordered_map<string, Gene*> gene_lookup;
    vector<string> chrom_order;
    parse_annotation(ann, genome, id_to_symbol, samples.size(), chrom_order, gene_lookup);
    link_pathways(path_file, pathways, symbol_to_ids, gene_lookup);

    parse_vcf(vcf, samples, sample_index, genome);

    //
    // statistics & output
    //
    vector<Gene*> all_genes;
    vector<Row>   rows;
    gene_stats(chrom_order, genome, samples, min_sites, all_genes);
    pathway_stats(pathways, all_genes, samples, rows, min_genes, ndraws, seed);
    write_rows(prefix + ".pathways.tsv", rows, pathways);
    write_gene_hits(prefix + ".gene_hits.tsv", all_genes);
    write_sample_ho(prefix + ".sample_ho.tsv", all_genes, samples);
    write_pop_means(prefix + ".pop_means.tsv", all_genes);
    write_pathway_sample(prefix + ".pathway_sample.tsv", pathways, all_genes, samples, min_genes, num_sets, seed);

    // clean up
    clean_up(samples, genome);

    return 0;
}