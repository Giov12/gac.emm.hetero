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
const string BP_PREFIX = "Bear_Paw";       // sample ids starting with this are bear paw
const string PAULINA_PREFIX  = "Paulina";  // sample ids starting with this are Paulina
const string BARABARA_PREFIX = "Barabara"; // sample ids starting with this are Barabara
const string SCAFFOLD_PREFIX = "JACDQ";    // only compute Het on autosomes
const string MT        = "MT";             // haploid for all, so skip
const string Y         = "Y";              // haploid for males, missing in females, so skip
const string X         = "XIX";            // haploid for males 2.5 Mb and onwards
const uint   PAR_END   = 2500000;          // end of the pseudoautosomal region on X

enum mtType {
    ENA = 0,
    TNP = 1
};

enum SexInfo {
    ALL    = 0,
    Male   = 1,
    Female = 2,
    NCateg = 3 // number of categories
};

//
// populations. A sample can belong to several at once:
// e.g. a Paulina fish is in ENA_all and Paulina
//
enum Pop {
    ENA_ALL   = 0, // every fish carrying the ENA mitotype
    TNP_ALL   = 1, // every fish carrying the TNP mitotype
    OTHER_ENA = 2, // ENA mitotype, not Paulina / Barabara / Bear Paw
    OTHER_TNP = 3, // TNP mitotype, not Paulina / Barabara / Bear Paw
    BEAR_PAW  = 4,
    PAULINA   = 5,
    BARABARA  = 6,
    NPops     = 7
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
// the different categories a position can fall into
//
enum SiteType {
    GENOME              = 0,
    PC_EXON             = 1, // exon of any protein-coding gene
    PC_GENIC            = 2, // gene body of any protein-coding gene
    NON_MitoCarta_EXON  = 3, // exon of a protein-coding gene not part of MitoCarta
    NON_MitoCarta_GENIC = 4, // gene body of a protein-coding gene not part of MitoCarta
    MitoCarta_EXON      = 5, // exon of a gene-set gene
    MitoCarta_GENIC     = 6, // gene body of a gene-set gene
    NTypes              = 7
};

//
// create a similar struct as above,
// but design it to genes
//
enum GeneSiteType {
    EXON   = 0,
    BODY   = 1, // exon + intron
    NTypes = 2
};
struct Exon {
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

struct PopTally {
    double he_sum = 0.0; // sum of per-site He
    ulong  sites  = 0;   // sites with at least 2 called alleles
};

class Sample {
private:
    mtType  _mtype;
    SexInfo _sex;
    bool    _in_vcf = false;
public:
    string       id;
    vector<uint> pops;
    ulong        het[SiteType::NTypes]    = {0};
    ulong        called[SiteType::NTypes] = {0};

    Sample(string &id, mtType m, SexInfo s){
        this->id     = id;
        this->_mtype = m;
        this->_sex   = s;
    }

    ~Sample(){
        delete[] this->het;
        delete[] this->called;
        this->pops.clear();
    }

    mtType mtType(void) const {
        return this->_mtype;
    }

    SexInfo SexInfo(void) const {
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
    bool _coding       = false;
    bool _mitocarta    = false;
    uint _exonic_bases = 0;

public:
    string       id;
    string       name;
    uint         start;
    uint         end;
    vector<Exon> exons;

    //
    // each gene will hold counters for each sample
    //
    vector<ulong> het;
    vector<ulong> called;

    //
    // per population Het tallies
    //
    vector<PopTally> pop_tally;

    Gene (string id_, string name, uint start, uint end){
        this->id    = id_;
        this->name  = name;
        this->start = start;
        this->end   = end;
    };
    ~Gene(){
        this->exons.clear();
    }

    void add_exon(Exon exon){
        //
        // just add the exon for now
        // & then we will resolve
        // the exons at the end
        //

        this->exons.push_back(exon);
    }

    void resolve_exons(void){
        //
        // de-duplicate & merge overlapping exons
        //

        // handles empty
        if (this->exons.empty()){
            return;
        }
        else if (this->exons.size() == 1){
            // no need to loop
            this->_exonic_bases = this->exons[0].end - this->exons[0].start + 1;
        }

        vector<Exon> resolved;

        const int count = this->exons.size();
        resolved.reserve(count);

        //
        // sort to then just go exon by exon
        //
        sort(this->exons.begin(), this->exons.end(), []
            (const Exon &exon1, const Exon &exon2){
                if (exon1.start == exon2.start){
                    return exon1.end < exon2.end;
                }
                return exon1.start < exon2.start;
            }
        );

        this->_exonic_bases = this->exons[0].end - this->exons[0].start + 1;
        resolved.push_back(this->exons.front());
        int i = 1;

        while (i < count){
            Exon &prev = resolved.back();
            Exon &next = this->exons[i];

            // is there overlap?
            if (next.start <= prev.end){
                if (next.end > prev.end){ // merge if true
                    prev.end = next.end;
                }
            }
            else {
                this->_exonic_bases = next.end - next.start + 1;
                resolved.push_back(next);
            }
            i++;
        }
        this->exons = resolved;
    }

    bool is_exonic(uint pos){
        //
        // exons are ordered,
        // so just see if there is an overlap
        //

        for (uint i = 0; i < this->exons.size(); i++){
            const Exon &e = this->exons[i];
            if (e.start <= pos && pos <= e.end){
                return true;
            }
        }
        // no overlap
        return false;
    }

    void init_counters(const uint nsamples){
        this->het.assign(nsamples * GeneSiteType::NTypes, 0);
        this->called.assign(nsamples * GeneSiteType::NTypes, 0);
        this->pop_tally.assign(GeneSiteType::NTypes * Pop::NPops * SexInfo::NCateg, PopTally());
    }

    uint exonic_length(void) const {
        return this->_exonic_bases;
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

struct Chrom {
    vector<Gene*> genes;
    vector<uint> ends;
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
parse_popmap(const string &pop_file, vector<Sample*> samples, unordered_map<string, uint> &sample_index){

    //
    // read in the tsv file that contains the population map that includes
    // mtType and Sex info
    //

    ifstream fh(pop_file);

    if (!fh.is_open()){
        cerr << "Error: Unable to open " << pop_file << '\n';
        exit(EXIT_FAILURE);
    }

    string line, sample_id, pop;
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
        pop       = parts[1];
        sex       = parts[2][0];

        if (sex != 'M' && sex != 'F'){
            cerr << "Error: Found an invalid Sex entry. Expected M or F in column 3 in pop map."
                 << " Offending line:\n" << line;
            exit(EXIT_FAILURE);
        }

        mtType  m = pop == "ENA" ? mtType::ENA : mtType::TNP;
        SexInfo s = sex == 'M' ? SexInfo::Male : SexInfo::Female;
        Sample *sample = new Sample(sample_id, m, s);
        
        //
        // now determine the populations that will be assigned to this sample
        //

        bool bear_paw  = starts_with(sample_id, BP_PREFIX);
        bool paulina   = starts_with(sample_id, PAULINA_PREFIX);
        bool barabara  = starts_with(sample_id, BARABARA_PREFIX);
        bool not_other = (bear_paw || paulina || not_other);

        if (sample->mtType() == mtType::ENA){
            sample->pops.push_back(Pop::ENA_ALL);
            if (not_other == false){
                sample->pops.push_back(Pop::OTHER_ENA);
            }
        }
        else {
            sample->pops.push_back(Pop::TNP_ALL);
            if (not_other == false){
                sample->pops.push_back(Pop::OTHER_TNP);
            }
        }
        if (bear_paw){
            sample->pops.push_back(Pop::BEAR_PAW);
        }
        else if (paulina){
            sample->pops.push_back(Pop::PAULINA);
        }
        else if (barabara){
            sample->pops.push_back(Pop::BARABARA);
        }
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
                 unordered_set<string> &target_genes, const uint nsamples){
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
                g = new Gene(gene_id, gene_name, start, end);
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
        chrom                               = itr->first;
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

            if (starts_with(chrom, SCAFFOLD_PREFIX) && jtr->second->is_mitocarta()){
                unplaced++;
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
        ends.resize(genes.size());

        for (uint n = 0; n < genes.size(); n++){
            furthest = furthest >= chrom_genes[n]->end ? furthest : chrom_genes[n]->end;
            ends[n]  = furthest;
        }
    }

    cerr << "Loaded " << total << " genes\n";
    if (unplaced > 0){
        cerr << "Warning: " << unplaced << " mitocarta genes are on unplaced contigs\n";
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
find_genes(const uint pos, const Chrom &chrom, vector<Gene*> &hits, vector<bool> &exonic){
    //
    // collect every gene that has an overlap with pos &
    // whether pos is exonic in that gene
    //

    hits.clear();
    exonic.clear();

    if (chrom.genes.empty()){
        return ;
    }

    const uint ngenes = chrom.genes.size();

    //
    // first gene whose running-max end reaches pos: every gene
    // before it ends before pos
    //
    uint left = 0, right = ngenes, mid;
    while (left < right){
        mid = left + (right - left) / 2;
        if (chrom.ends[mid] >= pos){
            right = mid;
        }
        else {
            left = mid + 1;
        }
    }

    // genes are sorted by start, so stop once one starts past pos
    while (left < ngenes){
        Gene *gene = chrom.genes[left];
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

int
parse_vcf(const string &vcf, const bool only_genic,
          unordered_map<string, vector<Gene*>> &genome){

    //
    // this function will be the main work horse for this
    // code
    //

    bool gzipped = is_compressed(vcf);
    gzFile gz_fh = NULL;
    ifstream txt_fh;

    open_in_filestream(gzipped, gz_fh, txt_fh, vcf);
    
    //
    // sample -> number of total & hetero sites for this sample
    //
    
    vector<string> parts;
    vector<Sample> samples;
    vector<Gene*> *genes;
    vector<uint> gene_ends;
    string line, sample, chrom, curChrom;
    uint   pos, ngenes, furthest;
    bool   eof = false; // default value
    uint valid_sites = 0;

    while (true){
        if (gzipped){
            line = get_gzline(gz_fh, eof);
            if (eof){
                break; // end of parsing
            }
            
        }
        else {
            if (!getline(txt_fh, line)){
                break; // end of parsing
            }
        }

        if (line[0] == '#'){
            //
            // we may need to collect the sample indices
            // check for column starting with #CHROM 
            //
            if (line.size() > 6 && line.substr(0, 6) == "#CHROM"){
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
                for (uint i = 9; i < parts.size(); i++){
                    sample = parts[i];
                    samples.push_back({sample, 0, 0});
                }
            }
            continue;
        }

        if (samples.empty()){
            cerr << "Error: Could not find #CHROM header containg sample information\n";
            exit(1);
        }

        // remove last line character
        while (!line.empty() && (line.back() == '\n' || line.back() == '\r')){
            line.pop_back();
        }

        if (line.empty()){
            continue;
        }
        parse_tabular(line, parts);

        bool valid = true;

        if (only_genic){ // we care only about the exonic regions
            chrom = parts[0];

            if (genome.count(chrom) == 0){
                continue; // no genes on this chrom
            }
            
            if (chrom != curChrom){
                // create the new vectors
                curChrom = chrom;
                genes    = &genome[chrom];
                ngenes   = genes->size();
                furthest = 0;
                gene_ends.clear();
                gene_ends.resize(ngenes);

                for (uint n = 0; n < ngenes; n++){
                    if ((*genes)[n]->end > furthest){
                        furthest = (*genes)[n]->end; 
                    }
                    gene_ends[n] = furthest;
                }
            }
            
            // check if this position is exonic
            pos = (uint)stoi(parts[1]);

            // this is not an exonic site
            if (!is_exonic(pos, genes, gene_ends)){
                valid = false;
                // continue;
            }
            else {
                valid_sites++;
            }
        }

        if (!valid){
            continue;
        }

        for (uint i = 9; i < parts.size(); i++){
            uint sample_idx = i - 9;
            string geno     = parts[i];
            geno            = geno.substr(0, geno.find(':')); 
            if (geno.find('.') != string::npos){ // missing data
                continue;
            }
            samples[sample_idx].tot++;
            samples[sample_idx].het += is_hetero(geno);
        }

    } // end of file parsing

    close_in_filestream(gzipped, gz_fh, txt_fh);

    if (only_genic){
        cerr << "Total exonic sites scanned " << valid_sites << '\n';
    }

    cerr << std::fixed << setprecision(3);
    
    for (uint i = 0; i < samples.size(); i++){
        Sample &s = samples[i];
        double hetero = s.tot > 0 ? ((double)s.het / (double)s.tot) * 100.0 : 0.0;
        cerr << "Sample " << s.sample << ' ' << hetero << "% hetero\n";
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
         << "  <prefix>.pops.tsv     per-population (all / F / M) mean He per region class\n"
         << "  <prefix>.genes.tsv    per-gene per-sample counts & per-population He\n";
    exit(1);
}


int main(int argc, char *argv[]){

    string vcf, ann, gene_file, arg, pop_file, prefix = "gac_het";
    
    // expect at least a single argument
    if (argc < 2){
        help();
    }

    for (int i = 1; i < argc; i++){
        arg = argv[i];
        if (arg == "-h"){
            help();
        }
        if (i + 1 > argc){
            cerr << "Error: " << arg << " is missing a value or is unknown\n";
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
    const uint nsamples = samples.size();
    parse_annotation(ann, genome, target_genes, nsamples);

    
    // parse the vcf file
    parse_vcf(vcf, use_ann, genome);

    return 0;
}