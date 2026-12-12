import pandas as pd
import numpy as np
import random
import requests
import time



#########################
### MUTANT GENERATION ###
#########################

def generate_mutant_fragments(fragments_df, ref_seq):
    library_records = []

    # For each fragment listed in the fragment spreadsheet
    for idx, row in fragments_df.iterrows():
        # Retrieve and standardize the data
        lib_id = row['library']
        frag_id = row['frag']
        inner_seq = row['mut_seq'].upper()
        oh_5 = row["5'-oh"].upper()
        oh_3 = row["3'-oh"].upper()
        
        # Find the starting position of the mutable sequence, error if not
        start_pos = ref_seq.find(inner_seq)
        if start_pos == -1:
            print(f"ERROR: Fragment L{lib_id}-F{frag_id} inner sequence not found in reference.")
            continue
        
        # Find the string indices of the in-frame codons within the mutable sequence
        mutable_indices = []
        # For each nt in the sequence (except the last two, which cannot be a full codon)
        for i in range(0, len(inner_seq) - 2):
            # Get the global position in the sequence
            global_pos = start_pos + i
            # Check if its position is divisible by 3
            if global_pos % 3 == 0:
                mutable_indices.append(i)

        # Helper to record mutant seq to dataframe
        def make_record(seq, mut_count):
            return {
                "library": lib_id,
                "frag": frag_id,
                "mut_seq": seq,
                "n_mut_codons": mut_count,
                "5'-oh": oh_5,
                "3'-oh": oh_3
            }

        # Record wild-type
        library_records.append(make_record(inner_seq, 0))

        # For each mutable codon start
        for i in mutable_indices:
            # Swap the codon with NNK
            mut_seq = inner_seq[:i] + "NNK" + inner_seq[i+3:]
            # Record single mutant
            library_records.append(make_record(mut_seq, 1))

            # For every subsequent mutable codon start
            for j in [x for x in mutable_indices if x > i]:
                # Swap the codon with NNK
                mut_2 = mut_seq[:j] + "NNK" + mut_seq[j+3:]
                # Record double mutant
                library_records.append(make_record(mut_2, 2))

    return pd.DataFrame(library_records)



#########################
### PRIMER GENERATION ###
#########################

def get_neb_tm(sequence, conc, polymerase, offset):
    '''Queries NEB API for Tm'''
    try:
        url = f'https://tmapi.neb.com/tm/{polymerase}/{conc}/{sequence}'
        r = requests.get(url, timeout=5)
        if r.status_code == 200:
            data = r.json()
            raw_tm = data.get("data", {}).get('tm1', 0)
            adjusted_tm = raw_tm + offset
            return adjusted_tm
    except:
        pass
    return None

def get_rev_comp(seq):
    '''Returns the reverse complement of a DNA sequence'''
    complement = {'A': 'T', 'C': 'G', 'G': 'C', 'T': 'A'}
    return "".join(complement.get(base, base) for base in reversed(seq))

def check_orthogonality(new_seq, existing_seqs):
    '''
    Checks for primer dimers, mispriming, and hairpins.
    Reject if:
    1. 8-mer shared in candidate primer and reverse complement.
    2. 3' 5-mer shared in candidate primer and reverse complement.
    3. 8-mer shared in candidate primer and any of the existing sequences or their reverse complement
    4. 3' 5-mer shared candidate primer and any of the existing sequences or their reverse complement
    '''
    # Generate reverse complement
    rev_new = get_rev_comp(new_seq)
    
    # 8-mer self complimentarity check
    for i in range(len(new_seq) - 8 + 1):
        kmer = new_seq[i:i+8]
        if kmer in rev_new:
            return False
    
    # 3' 5-mer self complimentarity check
    if new_seq[-5:] in rev_new: 
        return False

    if not existing_seqs:
        return True

    for ex_seq in existing_seqs:
        rev_ex = get_rev_comp(ex_seq)

        # Homology check (Prevents binding to the same template site)
        # 8-mer
        for i in range(len(new_seq) - 8 + 1):
            if new_seq[i:i+8] in ex_seq:
                return False
        # 3' 5-mer
        if new_seq[-5:] in ex_seq:
            return False
        if ex_seq[-5:] in new_seq:
            return False

    # Complementarity check (Prevents cross-dimers)
    for i in range(len(new_seq) - 8 + 1):
        if new_seq[i:i+8] in rev_ex:
            return False
        # 8-mer    
        if new_seq[-5:] in rev_ex:
            return False
        # 3' 5-mer    
        if ex_seq[-5:] in rev_new:
            return False
    return True

def generate_candidate_seq(length=20, target_gc_count=10):
    """Generates random sequence with structural checks (3' Clamp, No Homopolymers)."""
    target_gc_count = max(4, min(length, target_gc_count))
    num_at = length - target_gc_count
    bases = (['G', 'C'] * target_gc_count) + (['A', 'T'] * num_at)
    
    while True:
        random.shuffle(bases)
        seq = "".join(bases[:length])
        
        # Rule 1: No Homopolymers > 3 (e.g. AAAA)
        if any(b*4 in seq for b in ['A','C','G','T']):
            continue
            
        # Rule 2: 3' Clamp (Ends in G or C for polymerase efficiency)
        if seq[-1] not in ['G', 'C']:
            continue
            
        return seq

def optimize_primer(
    target_tm, 
    tm_offset,
    primer_length, 
    primer_conc, 
    polymerase, 
    existing_seqs,
    ):
    """
    Feedback Loop:
    1. Generate seq with estimated GC.
    2. Check Tm.
    3. Adjust GC and retry.
    """
    current_gc = 10 # Start guess
    attempts = 0
    history = set()
    
    while True:
        seq = generate_candidate_seq(primer_length, current_gc)
        
        # Avoid repeat checks
        if seq in history: continue

        # Add current seq to history
        history.add(seq)
        
        # Check orthoganality
        if not check_orthogonality(seq, existing_seqs):
            continue

        
        tm = get_neb_tm(seq, primer_conc, polymerase, tm_offset)
        time.sleep(0.2) # Delay between API calls
        
        if tm is None: continue 
        
        diff = tm - target_tm
        
        # Success condition (+/- 0.5 C)
        if abs(diff) <= 0.5:
            print(f"  -> Found: {seq} (Tm: {tm:.1f})")
            return seq, tm
            
        # Adjust GC based on result
        attempts += 1
        if attempts > 100: # Failsafe
             print(f"  Warning: Could not perfectly optimize. Taking closest.")
             return seq, tm

        if diff > 0: # Too high, reduce GC
            current_gc = max(4, current_gc - 1)
        else: # Too low, increase GC
            current_gc = min(14, current_gc + 1)

def generate_primer_dataframe(
    mut_df, 
    ref_seq, 
    name_prefix,
    target_tm, 
    tm_offset,
    primer_length, 
    primer_conc, 
    polymerase, 
    ):
    '''Generates primer matrix dataframe.'''
    primer_data = []

    # Forward primers grouped by fragment
    print("Generating forward primers (to ID fragments)...")
    fwd_groups = mut_df['frag'].drop_duplicates()
    
    for frag_num in fwd_groups:
        existing_seqs = {p["primer_seq"] for p in primer_data} if primer_data else {}
        
        print(f"Generating primer for Fragment {frag_num}")
        seq, tm = optimize_primer(
            target_tm, 
            tm_offset,
            primer_length, 
            primer_conc, 
            polymerase,
            existing_seqs 
        )
        
        primer_name = f"{name_prefix}F{frag_num}_F"
        
        primer_data.append({
            'primer_name': primer_name,
            'primer_seq': seq,
            'tm': round(tm, 1),
            'handle_seq': seq, # Fwd Handle == Fwd Primer
            'frag': frag_num,
            'lib': np.nan,
            'muts': np.nan
        })

    # Reverse primers grouped by library and mutation count
    print("\nGenerating reverse primers (to ID lib+mut)...")
    rev_groups = mut_df[['library', 'n_mut_codons']].drop_duplicates()
    
    for _, row in rev_groups.iterrows():
        existing_seqs = {p["primer_seq"] for p in primer_data} if primer_data else {}
        lib_num = row['library']
        n_mut = row['n_mut_codons']

        print(f"Generating primer for Library {lib_num}, {n_mut}-Mutant")
        seq, tm = optimize_primer(
            target_tm, 
            tm_offset,
            primer_length, 
            primer_conc, 
            polymerase,
            existing_seqs 
        )
        
        # Handle is Reverse Complement for Reverse Primers
        handle_seq = get_rev_comp(seq)

        primer_name = f"{name_prefix}L{lib_num}M{n_mut}_R"
        
        primer_data.append({
            'primer_name': primer_name,
            'primer_seq': seq,
            'tm': round(tm, 1),
            'handle_seq': handle_seq,
            'frag': np.nan,
            'lib': lib_num,
            'muts': n_mut
        })

    # Reorder columns and create dataframe
    cols = ["primer_name", "primer_seq", "tm", "handle_seq", "frag", "lib", "muts"]
    return pd.DataFrame(primer_data)[cols]



######################
### OLIGO ASSEMBLY ###
######################

def attach_handles(mut_df, primer_df):
    '''Helper to map handles to their respective oligos in the full mutant dataframe.'''
    df = mut_df.copy()
    
    # Forward Map: Frag -> Handle
    fwd_df = primer_df[primer_df['frag'].notna()].copy()
    fwd_map = fwd_df.set_index('frag')['handle_seq'].to_dict()
    
    # Reverse Map: (Lib, Muts) -> Handle
    rev_df = primer_df[primer_df['lib'].notna()].copy()
    rev_map = rev_df.set_index(['lib', 'muts'])['handle_seq'].to_dict()
    
    df["5'-handle"] = df.apply(lambda r: fwd_map.get(r['frag']), axis=1)
    df["3'-handle"] = df.apply(lambda r: rev_map.get((r['library'], r['n_mut_codons'])), axis=1)
    
    return df

def build_full_oligo(row, gg_f, gg_r, spacer):
    """
    Assembles a single full oligo.
    """
    seq = row['mut_seq'].upper()
    oh_5 = row["5'-oh"].upper()
    oh_3 = row["3'-oh"].upper()
    
    block_5 = row["5'-handle"] + gg_f + spacer + oh_5
    block_3 = oh_3 + spacer + gg_r + row["3'-handle"]
        
    return block_5 + seq + block_3

def assemble_oligos(mut_df, primer_df, gg_f, gg_r, spacer):
    mut_df = attach_handles(mut_df, primer_df)
    mut_df['full_oligo'] = mut_df.apply(build_full_oligo, axis=1, args=(gg_f, gg_r, spacer))
    return mut_df