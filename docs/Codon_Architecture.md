# Codon Architecture



### enum base

A, B, R, . = 0b00,

G, H, K, S = 0b01,

C, D, M, W = 0b10,

T, V, Y, N = 0b11



### enum meta_base

NRML = 0b00, // read as AGCT

XCLD = 0b01, // read as BHDV

STRC = 0b10, // read as RKMY

BOND = 0b11  // read as .SWN



### enum marker

VOID, META = 0b00, // difference in semantic intent only

ONE  = 0b01,

TWO  = 0b10,

THREE= 0b11



#### enum treat_as

AGCT = 0b00,

WILD = 0b01



### enum shift

ZERO = 0b00,

ONE  = 0b01,

TWO  = 0b10,

MAX_SHIFT = 0b11



### enum IO_FORMAT

fna_DNA,

fna_RNA,

fna_PROT,

fna_PROT_w,

cdn_ASCII,

cdn_NUM,

cdn_BIN



### enum directive

WEAK,

STRICT



### class Codon



#### members

std::uint8_t bases{0} // private



#### constructors

Codon() = default 		// will create a special meta_codon ( VOID / NRML, NRML, NRML )

Codon(string_view, treat_as\&)   // will build either a codon or meta_codon

Codon(char, treat_as\&) 		// will build either a codon or meta_codon from ascii encoded Codons

Codon(const base\&) 		// will build a single base Codon

Codon(const meta_base\&, const meta_base\&, const meta_base\&) // will build a meta_codon

+copy constructor

+move constructor



#### getters

base get_base(shift)

meta_base get_meta_base(shift)



int to_int()

bitset<8> to_bin()

char to_ascii()



std::size_t _to_idx() // private conversion to an idx in the transmuter array

transmuter _transmute(std::size_t) // private method returns a transmuter at in the transmuter array

// struct transmuter { //stored in transmute.h for cheap AGCT conversions

// 	string_view dna,

//	string_view rna,

//	char prot,

//	string_view prot_w

// }



string_view to_dna()    // => _transmute()\[_to_idx].dna

string_view to_rna()    // => _transmute()\[_to_idx].rna

string_view to_prot()   // => _transmute()\[_to_idx].prot

string_view to_prot_w() // => _transmute()\[_to_idx].prot_w





string to_string(IO_FORMAT, Codon\& meta = {NRML, NRML, NRML}, conv_directive = WEAK)

// Special behavior to_string:

// fna_* Formats will output converted codon of *this

// cdn_* Formats will output combination, delimited by ! symbol which is not utilized in ascii encoding <meta>!<*this>

// fna_prot* can throw regularly on not-resolvable conversions

// examples:

// fna_DNA output for 00'00'11'10 and 11'11'01'11:   "TSY"

// fna_RNA output for 00'00'11'10 and 11'11'01'11:   "USY" // Ts are changed to Us

// fna_PROT and fna_PROT_w for 00'00'11'10 and 11'11'01'11 will always throw

//   TGC(Cys), TGT(Cys), TCC(Ser), TCT(Ser) variants cannot be resolved by directive::WEAK

// fna_PROT and fna_PROT_w for 00'00'11'11 and 11'11'01'10 will throw on directive::STRICT

//   TGA(Ter), TGT(Cys), TCA(Ser), TCT(Ser) variants can only be resolved weakly to "S" / "Ser"

// fna_PROT and fna_PROT_w can be resolved for WEAK and STRICT directives for 00'00'00'11 and 11'11'10'11

//   ACN variants all resolve to "S" / "Ser"

// cdn_INT output for 00'00'11'10 and 11'11'01'11:   "14!247" // variable length 4-6 -> max number 63!255, left side 1-2 char, right side 2-3 char

// cdn_BIN output for 00'00'11'10 and 11'11'01'11:   "00001110!11000111" // always 17 characters long

// cdn_ASCII output for 00'00'11'10 and 11'11'01'11: "L!v" // always 3 characters long



#### setters

void set_base(shift, base)

void set_meta_base(shift, meta_base)



void insert_right(base)	    // throws on full codon

void insert_left(base) 	    // throws on full codon

base squeeze_right(base)    // throws on not-full codon, return left-most base that is dropped

base squeeze_left(base)     // throws on not-full codon, return right-most base that is dropped

base pop(shift = MAX_SHIFT) // default pops right most base



### class base_ref

#### members

Codon* cdn{}

shift sh{ZERO}

