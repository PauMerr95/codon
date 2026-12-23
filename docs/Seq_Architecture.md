# Seq Architecture

### 

### class Seq

#### members

std::vector<Codon> seq{}



#### getters

base get_base(const_base_iterator it)



Codon\& front()

Codon\& back()



iterator begin()

iterator end()

const_iterator cbegin()

const_iterator cend()



base_iterator base_begin()

base_iterator base_end()

const_base_iterator base_cbegin()

const_base_iterator base_cend()



Codon get_codon(const_iterator it)

Codon get_codon(const_base_iterator start, int size_request = 3, bool overflow = true) // can overflow into adjacent codon to satisfy size request

Codon get_codon(const_base_iterator start, const_base_iterator end)



Seq subseq(const_iterator start, const_iterator end)

Seq subseq(const_base_iterator start, const_base_iterator end)



string to_string(IO_FORMAT fmt)



bool is_complement_to(Seq\& other)



std::size_t size() // seq.size() number of codons

std::size_t length(directive dir = WEAK) // number of bases

// WEAK: only removes missing spots in front and back 3\*size() in O(1)

// STRICT: traverses seq skipping meta_codons and incomplete codons in O(n)



#### setters

Seq::iterator insert(iterator it, base)

Seq::iterator insert(iterator it, Codon)

Seq::iterator insert(iterator it, Seq)

Seq::iterator insert(base_iterator bIt, base)

Seq::iterator insert(base_iterator bIt, Codon)

Seq::iterator insert(base_iterator bIt, Seq)



void push_back(base)

void push_back(Codon\&)

void push_back(Seq\&)

void push_back(Codon\&\&) // will internally try to use emplace_back or move (depends on overhang)

void push_back(Seq\&\&)   // will internally try to use emplace_back or move (depends on overhang)

// push_back are not O(1) because there might be alignment discrepancies to be corrected if frames are not compatible



Seq::base_iterator insert(base_iterator start, base_iterator end)



Seq pop(iterator start, iterator end)

Seq pop(base_iterator start,_base_iterator end)



void flip()

void flip(iterator start, iterator end)

void flip(base_iterator start, base_iterator end)



void reverse()

void reverse(iterator start, iterator end)

void reverse(base_iterator start, base_iterator end)





### class Seq::iterator

### class Seq::const_iterator

### class Seq::base_iterator

### class Seq::const_base_iterator

base iterators hold an additional shift state -> when derefenced they return base_ref or a base enum for the const version



### INVARIANTS

1. All Codons between front() and back() are full codon of length 3 or meta_codons.
2. to_string(IO_FORMAT) will handle meta_codons by converting the following Codon of a higher index. The meta_codon is not converted.

3\. flip converts meta_codons and the following Codon of a higher index to represent semantically, complementary wildcards.

&#x20;  Because of the architecture this does not require a change to the meta_codon. The encoding Codon might change dependig on the meta_base.

&#x20;  e.g. {BOND | 01 => S} =flip=> {BOND | 01 => S}

&#x09;{BOND | 00 => _} =flip=> {BOND | 00 => _}

&#x09;{XCLD | 10 => D} =flip=> {XCLD | 10 => H}

&#x09;{STRC | 00 => R} =flip=> {STRC | 11 => Y}

4\. Insert, push_back and pop will create, maintain, extend or delete meta_codons to keep semantic meaning intact.

5\. base_iterators and iterators do not check or hold state on surrounding objects (e.g. if there is a meta_codon before),

custom Seq modification is possible but the integrity of the Seq and it's invariants becomes the consumers responsibility.

