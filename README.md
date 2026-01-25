# nnk-mutagenesis-oligo-generator
Customizable script to generate list of NNK oligos for site saturation mutagenesis.

## Introduction
The method for generating oligos follows some of the basic principles described in [Frei et al., 2025](https://www.nature.com/articles/s41551-025-01353-4) but with some optimizations.

The basic principle is as follows:
1. Split the sequence of interest into ~48 nt fragments.
2. For each fragment, generate an oligo for each possible sequence where one of each codon is replaced with an NNK degenerate codon and for each possible sequence with a pair of codons replaced.
3. Reserve 4-nt regions of homology, optimized as overhangs for Golden Gate (GG) assembly.
4. Repeat 1-3 more times with the fragmentation sites offset such that formerly constant 4-nt sites for GG are now mutated.

This library of oligos, when mixed with wild-type fragments at varied ratios, enables the generation of highly tunable and unbiased mutant libraries.

## Pipeline
### Setup
To generate the oligos, we need to decide the following first:
- WT sequence(s)
    - This is your baseline sequence designed for your expression system. 
    - "sequence(s)" because you may use multiple alleles as a WT baseline, just know that the number of oligos will scale linearly.
- Number of fragments / fragment length
    - Frei et al. used 11-12 fragments of 48 nt for their 201 amino acid spike protein RBD. The more fragments you have, the more potential there is for mutation, but smaller proteins are likely less tolerant to mutations as they constitute a larger fraction of the protein.
- Number of sub-libraries
    - Frei et al. used 4 sub-libraries without much discussion why. In theory, you can achieve full coverage with 3 sub-libraries. At 2 sub-libraries, you lose double mutants where desired mutant codons fall within the homology for sub-library 1 and sub-library 2. 1 library creates complete dead zones at the homology sites. Choose what's best for your question and budget.
- Candidate 4-nt homology site with optimal fidelity
    - Not all 4-nt GG overhangs are created equal. As you decide how to split up your protein, use [NEB's Ligase Fidelity Viewer](https://ligasefidelity.neb.com/viewset/run.cgi) to optimize for Golden Gate assembly efficiency. Note that you'll be assembling the sub-libraries separately, so it's only necessary to have high fidelity within sub-libraries.

Once these have been decided, you should go into a DNA viewer software and plan out the fragments for each of your sub-libraries. Frei et al. experience reduced mutation coverage at the GG homology sites, so avoid placing these at critical residues if possible.

When mapped, assemble your fragments into a spreadsheet with the following columns: 
- library
    - Numerical identifier for sub-library
- fragment
    - Numerical identifier for fragment
- mut_seq
    - The sequence to be mutated. Excludes 4-nt GG homology
- 5'-oh
    - 5' GG overhang. Overhang for fragment 1 is determined by your acceptor vector.
- 3'-oh
    - 3' GG overhang. Overhang for last fragment is determined by your acceptor vector.
- origin
    - Identifier for origin sequence. Useful if you have different alleles.

### Mutant library generation
1. Inputs:
    - Pandas Dataframe initialized from fragment spreadsheet.
    - Dictionary mapping "origin" identifier to the full DNA sequence.
2. For each fragment:
    1. Store wild-type oligo (these are included in the oligo pool order)
    2. Map the fragment to the reference sequence. Record its start position.
    3. For each position in the fragment:
        1. Calculate position in reference sequence (start position + current position).
        2. Determine if in frame (position in ref % 3 == 0). If yes, store as a mutable index.
    4. For each mutable index:
        1. Replace seq[index:index+3] with NNK. Store oligo.
        2. For each mutable index thereafter:
            1. Replace seq[index:index+3] with NNK. Store oligo.

### Generate amplification handles
Frei et al. used oligos that only identified the different fragments, implying that they ordered different pools for each sublibrary and for each mutant number (since they mixed WT, single mutants and double mutants at different ratios). That gets quite expensive.

However, by using the amplification handles as unique identifiers, we can have all the oligos synthesized in one pool, using PCR to separate out different libraries, mutants, and fragments.

To be able to uniquely amplify by fragment, sub-library, and number of mutations, we can create a primer matrix, where the forward primer identifies the fragment (and optionally, origin) and the reverse primer identifies the sub-library and number of mutations. In the case of the AVR-Pik NNK library, I achieve 63 possible products (frag. 1-7, sub-lib. 1-3, 0-2 mut.) with 15 primers.

To generate the handles, I do the following:
1. Establish handle parameters: length, Tm, Polymerase (I use Phusion HF) type.
2. Generate a random handle candidate with an initial guess at GC content.
3. Check for orthogonality, rejecting if there's a shared 8-mer or >75% sequence identity.
4. Use NEB Tm Calculator API to retrieve Tm of candidate handle for polymerase of interest.
5. Determine whether Tm is above or below target. If above, decrease GC. If above, increase GC. If correct, store.

This returns a primers dataframe with a primer name, sequence, tm, handle sequence (reverse complement for reverse primers), and metadata on what it identifies (frag. and origin or lib. and n mut.). 

### Assemble final oligos
We now have all the pieces to create the full oligos for ordering. After mapping the handles to their corresponding oligos, I assemble the full oligo as:

5'handle - BsaI - spacer - 5'OH - mut seq - [if last frag, STOP] - 3'OH - spacer - BsaI - 3'handle

IDT expects these in an excel sheet with columns "Pool name" and "Sequence", so this is the final output.