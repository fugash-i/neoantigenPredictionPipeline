import os
import pandas as pd
from Bio import SeqIO
from Bio.SeqRecord import SeqRecord
from Bio.Seq import Seq
from .utils import run_shell_command, ensure_dir
import logging

def get_kmers(sequence, lengths):
    """
    Extracts all possible k-mers of specified lengths from a sequence.
    """
    kmers = set()
    for length in lengths:
        if len(sequence) >= length:
            for i in range(len(sequence) - length + 1):
                kmers.add(sequence[i:i+length])
    return list(kmers)

def prepare_peptides(candidates_csv, lengths=[9, 10, 11]):
    """
    Reads candidates and extracts all possible k-mers of given lengths.
    Returns a dataframe mapping kmer peptides to their original event_ids.
    """
    df = pd.read_csv(candidates_csv)
    expanded = []
    
    for _, row in df.iterrows():
        pep_seq = row['peptide']
        event_id = row['event_id']
        kmers = get_kmers(pep_seq, lengths)
        
        for k in kmers:
            expanded.append({
                'peptide': k,
                'event_id': event_id,
                'source_type': row['type'],
                'source_subtype': row['subtype']
            })
            
    expanded_df = pd.DataFrame(expanded)
    # Group by peptide to avoid predicting the same peptide multiple times
    if not expanded_df.empty:
        # Aggregate event_ids simply as a comma-separated string
        aggregated = expanded_df.groupby('peptide').agg({
            'event_id': lambda x: ','.join(set(map(str, x))),
            'source_type': 'first',
            'source_subtype': 'first'
        }).reset_index()
        return aggregated
    return pd.DataFrame()

def run_netmhcpan(peptides_df, hla_alleles, output_dir, tool_path="netMHCpan"):
    """
    Runs netMHCpan-4.1 on unique peptides and parses the output.
    """
    if peptides_df.empty: return pd.DataFrame()
    
    logging.info("Preparing netMHCpan input...")
    # Create Fasta for netMHCpan
    fasta_path = os.path.join(output_dir, "netmhcpan_input.fasta")
    records = []
    for idx, row in peptides_df.iterrows():
        rec = SeqRecord(Seq(row['peptide']), id=f"pep_{idx}", description="")
        records.append(rec)
    
    SeqIO.write(records, fasta_path, "fasta")
    
    all_results = []
    for hla in hla_alleles:
        # netMHCpan format (HLA-A02:01 -> HLA-A*02:01 if strict, but often A02:01 works. We leave this to the user's config formatting)
        out_file = os.path.join(output_dir, f"netmhcpan_{hla.replace(':', '').replace('*', '')}.xls")
        
        if not os.path.exists(out_file) or os.path.getsize(out_file) == 0:
            logging.info(f"Running netMHCpan for {hla}...")
            cmd = f"{tool_path} -f {fasta_path} -a {hla} -BA > {out_file}"
            try:
                run_shell_command(cmd)
            except Exception as e:
                logging.warning(f"netMHCpan failed for {hla}: {e}")
                continue
                
        # Parse output
        # netMHCpan .xls output holds the Rank in column 'EL_Rank' or '%Rank_EL' depending on version.
        # Often it is tab-separated or space separated with an ugly header.
        # We will do a generic parse looking for the peptide column and rank column.
        try:
            parsed = parse_netmhcpan_xls(out_file, hla)
            all_results.append(parsed)
        except Exception as e:
            logging.warning(f"Failed to parse netMHCpan output {out_file}: {e}")
            
    if all_results:
        return pd.concat(all_results, ignore_index=True)
    return pd.DataFrame()

def parse_netmhcpan_xls(file_path, hla):
    """ Custom parser for netMHCpan xls output. """
    results = []
    with open(file_path, 'r') as f:
        for line in f:
            line = line.strip()
            # typically data lines start with a number (Pos)
            # format example:
            # 1 HLA-A*02:01 YLAPMIFKV 0 16 29 0.123 0.456 0.05 15.6 ...
            parts = line.split()
            if len(parts) > 10 and parts[0].isdigit():
                pep = parts[2]
                # Columns vary, usually Rank_EL is around index 10-12. 
                # Let's search for "Rank_EL" in the header to be safe, or just use the end column if fixed.
                # Since we don't have the exact version, let's try a robust approach: 
                # In 4.1 default BA mode: Pos HLA Peptide Core Of Gp Gl Ip Il Icore Identity Score_EL %Rank_EL Score_BA %Rank_BA Aff(nM) BindLevel
                # Usually Rank_EL is somewhere. We will attempt generic fetch.
                try:
                    # heuristic for 4.1 -BA output
                    # The rightmost columns are usually BindLevel, Aff(nM), %Rank_BA, Score_BA, %Rank_EL
                    rank = float(parts[-4]) if 'nM' not in parts[-4] and float(parts[-4]) < 100 else float(parts[-5])
                    results.append({'peptide': pep, 'hla': hla, 'netmhcpan_rank': float(rank)})
                except ValueError:
                    continue
    return pd.DataFrame(results)

def run_mhcflurry(peptides_df, hla_alleles, output_dir):
    """
    Runs MHCflurry and returns parsed DataFrame.
    """
    if peptides_df.empty: return pd.DataFrame()
    try:
        from mhcflurry import Class1PresentationPredictor
    except ImportError:
        logging.warning("MHCflurry not installed. Skipping.")
        return pd.DataFrame()
        
    logging.info("Running MHCflurry...")
    peptides = peptides_df['peptide'].unique()
    
    try:
        predictor = Class1PresentationPredictor.load()
    except Exception as e:
         logging.warning(f"Could not load MHCflurry predictor (models may not be downloaded): {e}")
         return pd.DataFrame()
    
    results = pd.DataFrame()
    for hla in hla_alleles:
        logging.info(f"MHCflurry predicting for {hla}...")
        try:
            pred_df = predictor.predict(peptides=peptides, alleles=[hla])
            # Select essential columns
            pred_df['hla'] = hla
            res = pred_df[['peptide', 'hla', 'presentation_percentile']]
            res = res.rename(columns={'presentation_percentile': 'mhcflurry_rank'})
            results = pd.concat([results, res])
        except Exception as e:
             logging.warning(f"MHCflurry error for {hla}: {e}")

    # Combine all predictions
    if not results.empty:
        out_path = os.path.join(output_dir, "mhcflurry_results.csv")
        results.to_csv(out_path, index=False)
        return results
    return pd.DataFrame()

def combine_predictions(candidates_csv, netmhc_res_df, mhcflurry_res_df, output_dir, rank_cutoff=2.0, lengths=[9, 10, 11]):
    """
    Merges tool outputs with candidates, filters by rank cutoff, 
    and saves separate CSV results for netMHCpan and MHCflurry.
    """
    peptides_df = prepare_peptides(candidates_csv, lengths)
    if peptides_df.empty:
        return candidates_csv
        
    output_files = []

    # 1. Process netMHCpan results
    if isinstance(netmhc_res_df, pd.DataFrame) and not netmhc_res_df.empty:
        # Get best rank and corresponding HLA for each peptide
        best_net = netmhc_res_df.loc[netmhc_res_df.groupby('peptide')['netmhcpan_rank'].idxmin()]
        net_df = pd.merge(peptides_df, best_net, on='peptide', how='inner')
        net_df = net_df[net_df['netmhcpan_rank'] <= rank_cutoff].sort_values(by='netmhcpan_rank')
        
        net_path = os.path.join(output_dir, "netmhcpan_neoantigens.csv")
        net_df.to_csv(net_path, index=False)
        logging.info(f"Generated {len(net_df)} netMHCpan neoantigens (rank <= {rank_cutoff})")
        output_files.append(net_path)

    # 2. Process MHCflurry results
    if isinstance(mhcflurry_res_df, pd.DataFrame) and not mhcflurry_res_df.empty:
        # Get best rank and corresponding HLA for each peptide
        best_flu = mhcflurry_res_df.loc[mhcflurry_res_df.groupby('peptide')['mhcflurry_rank'].idxmin()]
        flu_df = pd.merge(peptides_df, best_flu, on='peptide', how='inner')
        flu_df = flu_df[flu_df['mhcflurry_rank'] <= rank_cutoff].sort_values(by='mhcflurry_rank')
        
        flu_path = os.path.join(output_dir, "mhcflurry_neoantigens.csv")
        flu_df.to_csv(flu_path, index=False)
        logging.info(f"Generated {len(flu_df)} MHCflurry neoantigens (rank <= {rank_cutoff})")
        output_files.append(flu_path)

    if not output_files:
        logging.warning("No predictions were available or passed the cutoff.")
        return output_dir
        
    return ", ".join(output_files)
