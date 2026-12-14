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

//
// Some custom code tailored towards cacluating average heterozygosity at
// multiple levels (genome-wide, protein-coding wide, mitocarta wide)
// for different categorizations of individuals: TNP, ENA, Bear Paw, Paulina, etc..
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

// for logging and writing

const string POP_LABLES[3] = {"Bear_Paw", "Paulina", "Barabara"};
const string REGION_LABELS[7] = { "cds", "gene_body"};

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

struct PopTally {
    double he_sum = 0.0; // sum of per-site He
    ulong  sites  = 0;   // sites with at least 2 called alleles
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

public:
    string           id;
    string           name;
    string           symbol; // based on human
    string           chrom;
    uint             start;
    uint             end;
    vector<Interval> cds;
    vector<string>   pathways; // mitocarta hierarchy strings

    //
    // each gene will hold counters for each sample
    //
    vector<ulong> het;
    vector<ulong> called;

    //
    // per population Het tallies
    //
    vector<PopTally> pop_tally;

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
    while (b > a && (str[b] == ' ' || str[b] == '\t' || str[b] == '"')){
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
            cerr << "Error: This code is hard coded to only work with "
                 << "Bear paw, Paulina, and Barabara stickleback samples. Found "
                 << sample_id << " with no recognized prefix in popmap\n";
            exit(EXIT_FAILURE);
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

    cerr << "Loaded " << samples.size() << " samples from " << pop_file << '\n';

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

    return 1;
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
                 unordered_set<string> &target_genes, const uint nsamples, 
                 vector<string> &chrom_order){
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
    
        if (chrom == MT || chrom == Y || starts_with(chrom, SCAFFOLD_PREFIX)){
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
            if (!jtr->second->is_coding()){
                continue; // skip non-coding genes
            }
            jtr->second->resolve_exons(); // collapse & merge exons
            jtr->second->init_counters(nsamples);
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
            exonic.push_back(gene->is_exonic(pos));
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
          unordered_map<string, Chrom> &genome, PopTally pop_tally[SiteType::NTypes][Pop::NPops][SexInfo::NCateg]){

    //
    // this function will be the main work horse for this
    // code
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
    vector<bool> hit_exonic;                           // pos is exonic at hit Gene
    uint alt_count[Pop::NPops][SexInfo::NCateg];       // counter for alt allele per pop & sex
    uint allele_n[Pop::NPops][SexInfo::NCateg];        // counter for all called alleles per pop & sex
    double he[Pop::NPops][SexInfo::NCateg];            // heterozyosity per pop & sex
    bool he_ok[Pop::NPops][SexInfo::NCateg];           // at least 2 alleles so He is defined
    bool in_region[SiteType::NTypes];                  // counters for each site type

    string line, curChrom;
    uint   pos, ncol = 0;
    bool   header = false, on_x = false;
    Chrom *chrom  = nullptr;
    vector<string> parts;

    // counters for logging to standard error
    ulong records = 0, used = 0, skip_chrom = 0, skip_indel = 0, skip_multi = 0;
    ulong haploid_calls = 0, male_x_calls = 0;
    ulong region_sites[SiteType::NTypes]= {0};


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

        if (line.compare(0, first_tab, curChrom) != 0){
            curChrom = line.substr(0, first_tab);
            chrom    = genome.count(curChrom) == 0 ? nullptr : &genome[curChrom];
            on_x     = curChrom == X;
        }

        if (curChrom == MT || curChrom == Y || starts_with(curChrom, SCAFFOLD_PREFIX)){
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
        // REF must be a valid nuc. Alt must be '.' (invariant site) or one
        // base (biallelic SNP). Indels, '*' & other non-traditional nucs are skipped
        // so they don't count in the denominator
        //
        set_field_bounds(line, tabs, 3, fs, fe);
        if (fe - fs != 1 || !is_base(line[fs])){
            skip_indel++;
            continue;
        }

        // only process biallelic sites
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

        // reset the counter
        for (uint p = 0; p < Pop::NPops; p++){
            for (uint x = 0; x < SexInfo::NCateg; x++){
                alt_count[p][x] = 0;
                allele_n[p][x]  = 0;
            }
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
            
            uint alts = 0;
            if (a1 > 0){
                alts++;
            }
            if (a2 > 0){
                alts++;
            }

            uint sex_grp = sample->sex() == SexInfo::Male ? SexInfo::Male : SexInfo::Female;

            // increment
            for (uint i = 0; i < sample->pops.size(); i++){
                uint p = sample->pops[i];
                alt_count[p][SexInfo::ALL] += alts;
                allele_n[p][SexInfo::ALL]  += 2;
                alt_count[p][sex_grp]      += alts;
                allele_n[p][sex_grp]       += 2;
            }

        } // end of k

        //
        // unbiased expected heterozygosity for a biallelic site:
        // He = n / (n - 1) * 2pq = 2k(n - k) / (n(n - 1)),
        // k = ALT alleles, n = called alleles. Needs n >= 2
        //
        for (uint p = 0; p < Pop::NPops; p++){
            for (uint x = 0; x < SexInfo::NCateg; x++){
                double n = allele_n[p][x];
                double k = alt_count[p][x];
                if (allele_n[p][x] >= 2){
                    he_ok[p][x] = true;
                    he[p][x]    = 2.0 * k * (n - k) / (n * (n - 1.0));
                }
                else {
                    he_ok[p][x] = false;
                    he[p][x]    = 0.0;
                }
            }
        }

        //
        // now check if there are any overlapping genes at this pos
        //
        find_genes(pos, chrom, hits, hit_exonic);
        
        // reset the site types
        for (uint t = 0; t < SiteType::NTypes; t++){
            in_region[t] = false;
        }

        in_region[SiteType::GENOME] = true;

        for (uint h = 0; h < hits.size(); h++){
            in_region[SiteType::PC_GENIC] = true;
            if (hit_exonic[h]){
                in_region[SiteType::PC_EXON] = true;
            }
            if (hits[h]->is_mitocarta()){
                in_region[SiteType::MitoCarta_GENIC] = true;
                if (hit_exonic[h]){
                    in_region[SiteType::MitoCarta_EXON] = true;
                }
            }
            else {
                in_region[SiteType::NON_MitoCarta_GENIC] = true;
                if (hit_exonic[h]){
                    in_region[SiteType::NON_MitoCarta_EXON] = true;
                }
            }
        }

        //
        // genome-level tallies
        //
        for (uint t = 0; t < SiteType::NTypes; t++){
            if (!in_region[t]){
                continue;
            }
            region_sites[t]++;

            for (uint s = 0; s < nsamples; s++){
                if (state[s] == SiteState::NOT_USED){
                    continue;
                }
                samples[s]->called[t]++;
                if (state[s] == SiteState::HET){
                    samples[s]->het[t]++;
                }
            }

            for (uint p = 0; p < Pop::NPops; p++){
                for (uint x = 0; x < SexInfo::NCateg; x++){
                    if (he_ok[p][x]){
                        pop_tally[t][p][x].he_sum += he[p][x];
                        pop_tally[t][p][x].sites++;
                    }
                }
            }
        }

        //
        // per-gene tallies: every overlapping gene gets the site
        //
        for (uint h = 0; h < hits.size(); h++){
            Gene *g = hits[h];

            for (uint gr = 0; gr < GeneSiteType::NGTypes; gr++){
                if (gr == GeneSiteType::EXON && !hit_exonic[h]){
                    continue; // intronic in this gene, so gene body only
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

                for (uint p = 0; p < Pop::NPops; p++){
                    for (uint x = 0; x < SexInfo::NCateg; x++){
                        if (he_ok[p][x]){
                            PopTally &t = g->pop_tally[(gr * Pop::NPops + p) * SexInfo::NCateg + x];
                            t.he_sum += he[p][x];
                            t.sites++;
                        }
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
         << "  used (SNP or invariant on assembled chromosomes): " << used << '\n'
         << "  skipped, MT / Y / unplaced contig: " << skip_chrom << '\n'
         << "  skipped, indel / symbolic / spanning deletion: " << skip_indel << '\n'
         << "  skipped, multiallelic: " << skip_multi << '\n'
         << "Male genotypes ignored past the XIX PAR (" << PAR_END << "): " << male_x_calls << '\n';

    if (haploid_calls > 0){
        cerr << "Warning: " << haploid_calls << " haploid genotype calls were ignored\n";
    }

    for (uint t = 0; t < SiteType::NTypes; t++){
        cerr << "  sites in " << REGION_LABELS[t] << ": " << region_sites[t] << '\n';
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
write_sample_table(const string &path, const vector<Sample*> &samples){

    //
    // one row per individual: observed heterozygosity (het calls / called sites)
    // for every type of site. Counts are kept so ratios can be re-derived
    //

    ofstream fh;
    open_out(path, fh);

    fh << "#sample\tmtType\tsex\tpopulations";
    for (uint t = 0; t < SiteType::NTypes; t++){
        fh << '\t' << REGION_LABELS[t] << "_het"
           << '\t' << REGION_LABELS[t] << "_called"
           << '\t' << REGION_LABELS[t] << "_het_rate";
    }
    fh << '\n';

    for (uint s = 0; s < samples.size(); s++){
        const Sample *sample = samples[s];

        fh << sample->id;

        if (sample->mt() == mtType::ENA){
            fh << "\tENA";
        }
        else {
            fh << "\tTNP";
        }

        if (sample->sex() == SexInfo::Male){
            fh << "\tM\t";
        }
        else {
            fh << "\tF\t";
        }

        for (uint i = 0; i < sample->pops.size(); i++){
            if (i > 0){
                fh << ',';
            }
            fh << POP_LABLES[sample->pops[i]];
        }

        for (uint t = 0; t < SiteType::NTypes; t++){
            fh << '\t' << sample->het[t] << '\t' << sample->called[t] << '\t';
            write_mean(fh, (double)sample->het[t], sample->called[t]);
        }
        fh << '\n';
    }

    fh.close();
    return 0;
}

int
write_pop_table(const string &path, const vector<Sample*> &samples,
                PopTally pop_tally[SiteType::NTypes][Pop::NPops][SexInfo::NCateg]){

    //
    // one row per population & sex: He averaged over sites for every type of region
    // On XIX past the PAR only females contribute, so the "all" and
    // "M" rows use fewer XIX sites there
    //

    // individual per population & sex
    uint pop_size[Pop::NPops][SexInfo::NCateg];
    for (uint p = 0; p < Pop::NPops; p++){
        for (uint x = 0; x < SexInfo::NCateg; x++){
            pop_size[p][x] = 0;
        }
    }
    
    for (uint s = 0; s < samples.size(); s++){
        for (uint i = 0; i < samples[s]->pops.size(); i++){
            uint p = samples[s]->pops[i];
            pop_size[p][SexInfo::ALL]++;
            if (samples[s]->sex() == SexInfo::Male){
                pop_size[p][SexInfo::Male]++;
            }
            else {
                pop_size[p][SexInfo::Female]++;
            }
        }
    }

    ofstream fh;
    open_out(path, fh);

    fh << "#population\tsex\tn_samples";
    for (uint t = 0; t < SiteType::NTypes; t++){
        fh << '\t' << REGION_LABELS[t] << "_He"
           << '\t' << REGION_LABELS[t] << "_sites";
    }
    fh << '\n';

    for (uint p = 0; p < Pop::NPops; p++){
        for (uint x = 0; x < SexInfo::NCateg; x++){
            fh << POP_LABLES[p] << '\t' << SEX_LABELS[x] << '\t' << pop_size[p][x];
            for (uint t = 0; t < SiteType::NTypes; t++){
                const PopTally &ptal = pop_tally[t][p][x];
                fh << '\t';
                write_mean(fh, ptal.he_sum, ptal.sites);
                fh << '\t' << ptal.sites;
            }
            fh << '\n';
        }
    }

    fh.close();

    //
    // quick look at the key comparison: mitocarta vs non-mitocarta exons per population
    //
    const uint show[3] = {GENOME, SiteType::MitoCarta_EXON, SiteType::NON_MitoCarta_EXON};
    cerr << "Population mean He (all sexes): genome, mitocarta_exon, non_mitocarta_exon\n";
    for (uint p = 0; p < Pop::NPops; p++){
        cerr << "  " << POP_LABLES[p];
        for (uint i = 0; i < 3; i++){
            const PopTally &t = pop_tally[show[i]][p][SexInfo::ALL];
            if (t.sites > 0){
                cerr << '\t' << t.he_sum / (double)t.sites;
            }
            else {
                cerr << "\tNA";
            }
        }
        cerr << '\n';
    }

    return 0;
}

int
write_gene_table(const string &path, vector<string> &chrom_order, const vector<Sample*> &samples,
                unordered_map<string, Chrom> &genome){

    //
    // one row per protein-coding gene: per-sample het & called counts and
    // per-population He for the exons & the whole gene body. Counts are
    // kept (not rates) so genes can be summed for any downstream gene set,
    // e.g. random gene sets matched for length as a null
    //

    ofstream fh;
    open_out(path, fh);

    const string GENE_REGION_LABELS[GeneSiteType::NGTypes] = {"exon", "genic"};

    fh << "#gene_id\tgene_name\tchrom\tstart\tend\tin_set\texon_bp\tgene_bp";
    for (uint s = 0; s < samples.size(); s++){
        for (uint gr = 0; gr < GeneSiteType::NGTypes; gr++){
            fh << '\t' << samples[s]->id << '.' << GENE_REGION_LABELS[gr] << ".het"
               << '\t' << samples[s]->id << '.' << GENE_REGION_LABELS[gr] << ".called";
        }
    }

    for (uint p = 0; p < Pop::NPops; p++){
        for (uint x = 0; x < SexInfo::NCateg; x++){
            for (uint gr = 0; gr < GeneSiteType::NGTypes; gr++){
                string col = POP_LABLES[p] + '.' + SEX_LABELS[x] + '.' + GENE_REGION_LABELS[gr];
                fh << '\t' << col << ".He" << '\t' << col << ".sites";
            }
        }
    }
    fh << '\n';

    for (uint i = 0; i < chrom_order.size(); i++){

        vector<Gene*> &genes = genome[chrom_order[i]].genes;

        for (uint j = 0; j < genes.size(); j++){
            Gene *g = genes[j];

            fh << g->id << '\t' << g->name << '\t' << g->chrom << '\t' << g->start << '\t' << g->end;
        
            if (g->is_mitocarta()){
                fh << "\t1";
            }
            else {
                fh << "\t0";
            }
            fh << '\t' << g->exonic_length() << '\t' << g->end - g->start + 1;

            for (uint s = 0; s < samples.size(); s++){
                for (uint gr = 0; gr < GeneSiteType::NGTypes; gr++){
                    fh << '\t' << g->het[s * GeneSiteType::NGTypes + gr]
                       << '\t' << g->called[s * GeneSiteType::NGTypes + gr];
                }
            }

            for (uint p = 0; p < Pop::NPops; p++){
                for (uint x = 0; x < SexInfo::NCateg; x++){
                    for (uint gr = 0; gr < GeneSiteType::NGTypes; gr++){
                        const PopTally &t = g->pop_tally[(gr * Pop::NPops + p) * SexInfo::NCateg + x];
                        fh << '\t';
                        write_mean(fh, t.he_sum, t.sites);
                        fh << '\t' << t.sites;
                    }
                }
            }
            fh << '\n';
        } // end of j
    } // end of i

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
    cerr << "Usage: ./calc_gac_het -v sites.vcf.gz -a ann.gtf.gz -s pop_map.tsv -g mitocarta_genes.txt [options]\n"
         << "\n"
         << "Required:\n"
         << "  -v  all-sites VCF (invariant + biallelic SNP records), prefiltered, optionally gzipped\n"
         << "  -a  GTF annotation with gene & exon records\n"
         << "  -p  population map: [sample][ENA|TNP][M|F], tab-delimited\n"
         << "  -m  mitocarta gene_ids, one per line\n"
         << "\n"
         << "Optional:\n"
         << "  -o  output prefix [default: gac_het]\n"
         << "  -h  this message\n"
         << "\n"
         << "Outputs:\n"
         << "  <prefix>.samples.tsv  per-sample observed heterozygosity per region class\n"
         << "  <prefix>.pops.tsv     per-population (all / M / F) mean He per region class\n"
         << "  <prefix>.genes.tsv    per-gene per-sample counts & per-population He\n";
    exit(1);
}


int main(int argc, char *argv[]){

    string vcf, ann, gene_file, arg, pop_file, prefix = "gac_het";
    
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
    parse_annotation(ann, genome, target_genes, nsamples, chrom_order);
    
    // parse the vcf file
    PopTally pop_tally[SiteType::NTypes][Pop::NPops][SexInfo::NCateg];
    parse_vcf(vcf, samples, sample_index, genome, pop_tally);

    // write output files
    write_sample_table(prefix + ".samples.tsv", samples);
    write_pop_table(prefix + ".pops.tsv", samples, pop_tally);
    write_gene_table(prefix + ".genes.tsv", chrom_order, samples, genome);

    // clean up
    clean_up(samples, genome);

    return 0;
}