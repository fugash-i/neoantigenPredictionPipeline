import os
import pandas as pd
import pysam
from Bio import SeqIO
from Bio.Seq import Seq
import logging
import gzip
from .utils import ensure_dir

def load_proteome(proteome_path):
    """
    Loads reference proteome into a dictionary.
    Keys: Gene IDs (e.g., ENSG000001...) and Gene Symbols.
    Values: List of protein sequences.
    """
    if not proteome_path or not os.path.exists(proteome_path):
        logging.warning(f"Proteome file not found: {proteome_path}. Frame correction disabled.")
        return {}
    
    logging.info(f"Loading proteome from {proteome_path}...")
    proteome = {}
    
    # .gz の場合は gzip で開く
    is_gz = proteome_path.endswith('.gz')
    open_func = gzip.open if is_gz else open
    mode = "rt" if is_gz else "r"
    
    with open_func(proteome_path, mode) as handle:
        for record in SeqIO.parse(handle, "fasta"):
            desc = record.description
            seq = str(record.seq)
            
            gene_id = None
            gene_symbol = None
            
            parts = desc.split()
            for p in parts:
                if p.startswith("gene:"):
                    gene_id = p.split(":")[1]
                    if "." in gene_id:
                        gene_id_base = gene_id.split(".")[0]
                        if gene_id_base not in proteome: proteome[gene_id_base] = []
                        proteome[gene_id_base].append(seq)
                if p.startswith("gene_symbol:"):
                    gene_symbol = p.split(":")[1]
                    
            if gene_id:
                if gene_id not in proteome: proteome[gene_id] = []
                proteome[gene_id].append(seq)
                
            if gene_symbol:
                if gene_symbol not in proteome: proteome[gene_symbol] = []
                proteome[gene_symbol].append(seq)
            
    logging.info(f"Loaded {len(proteome)} gene entries.")
    return proteome

def determine_correct_frame(upstream_seq, gene_id, gene_symbol, proteome):
    """
    Determines the correct reading frame (0, 1, or 2) by matching translated upstream sequence
    to known proteins for the gene.
    """
    if not proteome or not upstream_seq:
        return None
        
    known_prots = []
    if gene_id in proteome: known_prots.extend(proteome[gene_id])
    if gene_id and "." in gene_id:
        base = gene_id.split(".")[0]
        if base in proteome: known_prots.extend(proteome[base])
    if gene_symbol in proteome: known_prots.extend(proteome[gene_symbol])
    
    if not known_prots:
        return None
        
    seq_obj = Seq(upstream_seq)
    
    for frame in range(3):
        # Translate to find if this frame matches any known protein
        aa_seq = str(seq_obj[frame:].translate(to_stop=False))
        if len(aa_seq) < 5: continue # Too short
        
        for prot in known_prots:
            if aa_seq in prot:
                return frame
                
    return None

def extract_components(fasta, chrom, strand, Left, Middle, Right, L_flank_inc=30, L_flank_skip=45, L_anchor=60):
    """
    Extracts strictly the required sequences from genomic coordinates based on strand.
    Left, Middle, Right are 0-based half-open intervals (start, end).
    Middle can be None (for skip events).
    """
    L_flank = L_flank_inc if Middle else L_flank_skip
    
    if chrom not in fasta.references and chrom.replace('chr', '') in fasta.references:
        chrom = chrom.replace('chr', '')
        
    def get_seq(start, end):
        if start >= end: return ""
        seq = fasta.fetch(chrom, start, end)
        if strand == '-': seq = str(Seq(seq).reverse_complement())
        return seq.upper()
        
    uES, uEE = Left
    dES, dEE = Right
    
    if strand == '+':
        # 5'->3' goes Low->High. Left exon ends at uEE.
        anchor_start = max(uES, uEE - L_anchor)
        anchor_seq = get_seq(anchor_start, uEE)
        
        left_start = max(uES, uEE - L_flank)
        seq_left = get_seq(left_start, uEE)
        
        seq_mid = get_seq(Middle[0], Middle[1]) if Middle else ""
        
        right_end = min(dEE, dES + L_flank)
        seq_right = get_seq(dES, right_end)
        
        seq_full = seq_left + seq_mid + seq_right
        return anchor_seq, seq_full, len(seq_left)
    else:
        # 5'->3' goes High->Low.
        # Right exon (dES to dEE) is the 5' exon. The splice junction is at dES.
        anchor_end = min(dEE, dES + L_anchor)
        anchor_seq = get_seq(dES, anchor_end)
        
        right_end = min(dEE, dES + L_flank)
        seq_right = get_seq(dES, right_end)
        
        # Middle goes from Middle[1] down to Middle[0]
        seq_mid = get_seq(Middle[0], Middle[1]) if Middle else ""
        
        # Left exon (uES to uEE) is the 3' exon. The splice junction is at uEE.
        left_start = max(uES, uEE - L_flank)
        seq_left = get_seq(left_start, uEE)

        # For minus strand, seq_right is the 5' exon, seq_left is the 3' exon
        seq_full = seq_right + seq_mid + seq_left
        return anchor_seq, seq_full, len(seq_right)

def get_target_forms(diff, cutoff):
    """ Decide which forms ('Inc', 'Skip') to extract based on IncLevelDifference. """
    forms = []
    if pd.isna(diff):
        forms = ['Inc', 'Skip']
    else:
        if diff >= cutoff: forms.append('Inc')
        if diff <= -cutoff: forms.append('Skip')
    return forms

def parse_rmats_coords(row, event_type):
    """ Parses rMATS row into Left, Middle, Right components for Inc and Skip forms. """
    strand = row['strand']
    
    uES = int(row.get('upstreamES', 0))
    uEE = int(row.get('upstreamEE', 0))
    dES = int(row.get('downstreamES', 0))
    dEE = int(row.get('downstreamEE', 0))
    
    forms_dict = {}
    
    if event_type == 'SE':
        tES, tEE = int(row['exonStart_0base']), int(row['exonEnd'])
        forms_dict = {
            'Inc': {'Left': (uES, uEE), 'Middle': (tES, tEE), 'Right': (dES, dEE)},
            'Skip': {'Left': (uES, uEE), 'Middle': None, 'Right': (dES, dEE)}
        }
    elif event_type == 'RI':
        if strand == '+': intron = (uEE, dES)
        else: intron = (dEE, uES)
        forms_dict = {
            'Inc': {'Left': (uES, uEE), 'Middle': intron, 'Right': (dES, dEE)},
            'Skip': {'Left': (uES, uEE), 'Middle': None, 'Right': (dES, dEE)}
        }
    elif event_type == 'A5SS':
        sES, sEE = int(row['shortES']), int(row['shortEE'])
        lES, lEE = int(row['longExonStart_0base']), int(row['longExonEnd'])
        fES, fEE = int(row['flankingES']), int(row['flankingEE'])
        
        if strand == '+': mid = (sEE, lEE)
        else: mid = (lES, sES)
            
        forms_dict = {
            'Inc': {'Left': (sES, sEE), 'Middle': mid, 'Right': (fES, fEE)},
            'Skip': {'Left': (sES, sEE), 'Middle': None, 'Right': (fES, fEE)}
        }
    elif event_type == 'A3SS':
        sES, sEE = int(row['shortES']), int(row['shortEE'])
        lES, lEE = int(row['longExonStart_0base']), int(row['longExonEnd'])
        fES, fEE = int(row['flankingES']), int(row['flankingEE'])
        
        if strand == '+': mid = (lES, sES)
        else: mid = (sEE, lEE)
            
        forms_dict = {
            'Inc': {'Left': (fES, fEE), 'Middle': mid, 'Right': (sES, sEE)},
            'Skip': {'Left': (fES, fEE), 'Middle': None, 'Right': (sES, sEE)}
        }
    elif event_type == 'MXE':
        e1ES, e1EE = int(row['1stExonStart_0base']), int(row['1stExonEnd'])
        e2ES, e2EE = int(row['2ndExonStart_0base']), int(row['2ndExonEnd'])
        forms_dict = {
            'Inc': {'Left': (uES, uEE), 'Middle': (e1ES, e1EE), 'Right': (dES, dEE)},
            'Skip': {'Left': (uES, uEE), 'Middle': (e2ES, e2EE), 'Right': (dES, dEE)}
        }
        
    return forms_dict

def generate_peptides(rmats_dir, reference_fasta, output_dir, proteome_path=None, fdr_cutoff=0.05, delta_psi_cutoff=0.1):
    ensure_dir(output_dir)
    fasta_handler = pysam.FastaFile(reference_fasta)
    proteome = load_proteome(proteome_path)
    
    candidates = []
    
    for event_type in ['SE', 'RI', 'A5SS', 'A3SS', 'MXE']:
        file_path = os.path.join(rmats_dir, f"{event_type}.MATS.JC.txt")
        if not os.path.exists(file_path):
            continue
            
        df = pd.read_csv(file_path, sep='\t')
        if df.empty: continue
        
        if 'FDR' in df.columns: 
            df = df[df['FDR'] < fdr_cutoff]
            
        logging.info(f"Processing {event_type} events (N={len(df)} after FDR filter)")
            
        for _, row in df.iterrows():
            diff = row.get('IncLevelDifference', float('nan'))
            target_forms = get_target_forms(diff, delta_psi_cutoff)
            
            if not target_forms:
                continue
                
            gene_id = str(row.get('GeneID', '')).replace('"', '')
            gene_symbol = str(row.get('geneSymbol', '')).replace('"', '')
            chrom = row['chr']
            strand = row['strand']
            
            forms_dict = parse_rmats_coords(row, event_type)
            
            for form_name in target_forms:
                if form_name not in forms_dict: continue
                components = forms_dict[form_name]
                
                anchor_seq, seq_full, len_left = extract_components(
                    fasta_handler, chrom, strand, 
                    components['Left'], components['Middle'], components['Right'],
                    L_flank_inc=30, L_flank_skip=45, L_anchor=60
                )
                
                if not seq_full: continue
                
                correct_frame = determine_correct_frame(anchor_seq, gene_id, gene_symbol, proteome)
                target_frames = []
                
                if correct_frame is not None:
                    shift_to_left = len(anchor_seq) - len_left
                    start_frame = (correct_frame + shift_to_left) % 3
                    target_frames.append(start_frame)
                else:
                    target_frames = [0, 1, 2] # Fallback if no matching protein found
                
                seq_str = str(Seq(seq_full))
                for f in target_frames:
                    sub = seq_str[f:]
                    if len(sub) >= 24: # Require at least 8 AA possible
                        pep = Seq(sub).translate(to_stop=True)
                        if len(pep) >= 8:
                            candidates.append({
                                'event_id': row['ID'],
                                'type': event_type,
                                'subtype': form_name,
                                'peptide': str(pep),
                                'source_seq': seq_full,
                                'frame': f,
                                'frame_corrected': correct_frame is not None
                            })

    out_df = pd.DataFrame(candidates)
    if not out_df.empty:
        out_path = os.path.join(output_dir, "candidates.csv")
        out_df.to_csv(out_path, index=False)
        logging.info(f"Generated {len(out_df)} peptide candidates at {out_path}")
        return out_path
    else:
        logging.warning("No candidates found.")
        return None
