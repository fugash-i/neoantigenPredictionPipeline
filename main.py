import argparse
import sys
import os
import logging
from src.utils import setup_logging, load_config, ensure_dir, get_decompressed_file
from src.step1_mapping import fetch_sra_data, run_mapping
from src.step2_ase import run_stringtie, run_stringtie_merge, run_rmats
from src.step3_peptide import generate_peptides
from src.step4_prediction import run_netmhcpan, run_mhcflurry, combine_predictions

def main():
    parser = argparse.ArgumentParser(description="RNA-seq Splice Neoantigen Prediction Pipeline")
    parser.add_argument("--config", default="config/config.yaml", help="Path to config file")
    args = parser.parse_args()
    
    # Setup
    config = load_config(args.config)
    output_base_dir = config.get("output_directory", "./results")
    ensure_dir(output_base_dir) # Make sure dir exists first
    
    log_file_path = os.path.join(output_base_dir, "pipeline.log")
    setup_logging(log_file_path)
    
    logging.info("Starting Pipeline...")
    
    input_mode = config.get("input_mode", "sra")
    samples = config.get("samples", [])
    
    ref_index = config['references']['genome_index']
    ref_gtf = config['references']['gtf']
    ref_fasta = config['references']['fasta']
    proteome_path = config['references'].get('proteome')
    
    # Thresholds
    fdr_cutoff = config.get('filters', {}).get('fdr_threshold', 0.05)
    dpsi_cutoff = config.get('filters', {}).get('delta_psi_threshold', 0.1)
    rank_cutoff = config.get('filters', {}).get('binding_affinity_rank', 2.0)
    
    # Data Tracking
    sample_data = {} # {sample_id: {'bam': path, 'gtf': path}}

    # ---------------------------------------------------------
    # Execution within Decompressed References Context
    # ---------------------------------------------------------
    with get_decompressed_file(ref_gtf) as temp_gtf, get_decompressed_file(ref_fasta) as temp_fasta:
        
        logging.info("--- Phase 1: Mapping & Assembly ---")
        for sample in samples:
            sample_id = sample['sample_id']
            logging.info(f"Processing sample: {sample_id}")
            
            sample_out = os.path.join(output_base_dir, "alignments", sample_id)
            ensure_dir(sample_out)
            
            # Step 1: Mapping
            step1_dir = os.path.join(sample_out, "step1_mapping")
            if input_mode == 'sra':
                r1, r2 = fetch_sra_data(sample_id, step1_dir)
            else:
                r1 = sample['r1']
                r2 = sample['r2']
                
            bam_file = run_mapping(
                sample_id, r1, r2, ref_index, step1_dir,
                threads=config['tools']['hisat2']['threads'],
                dta=config['tools']['hisat2']['dta']
            )
            
            # Step 2a: Assembly (StringTie)
            step2_dir = os.path.join(sample_out, "gtf_file")
            gtf_file = run_stringtie(
                bam_file, temp_gtf, step2_dir, 
                threads=config['tools']['stringtie']['threads']
            )
            
            sample_data[sample_id] = {
                'bam': bam_file,
                'gtf': gtf_file,
                'out_dir': sample_out
            }

        # ---------------------------------------------------------
        # Phase 2: Analysis (Group Comparison or Single Mode)
        # ---------------------------------------------------------
        logging.info("--- Phase 2: Analysis ---")
        comparisons = config.get('comparisons', [])
        
        if comparisons:
            logging.info(f"Found {len(comparisons)} comparison(s) defined.")
            
            for comp in comparisons:
                comp_name = comp['name']
                group1_ids = comp['group1']
                group2_ids = comp.get('group2', [])
                
                logging.info(f"Starting comparison: {comp_name} ({len(group1_ids)} vs {len(group2_ids)})")
                
                comp_dir = os.path.join(output_base_dir, "comparisons", comp_name)
                ensure_dir(comp_dir)
                
                # Gather files
                g1_bams = [sample_data[sid]['bam'] for sid in group1_ids if sid in sample_data]
                g1_gtfs = [sample_data[sid]['gtf'] for sid in group1_ids if sid in sample_data]
                g2_bams = [sample_data[sid]['bam'] for sid in group2_ids if sid in sample_data]
                g2_gtfs = [sample_data[sid]['gtf'] for sid in group2_ids if sid in sample_data]
                
                if len(g1_bams) != len(group1_ids):
                    logging.warning(f"Some samples in group1 not found in processed data. Check sample IDs.")
                
                # Merge GTFs (StringTie Merge)
                all_gtfs = g1_gtfs + g2_gtfs
                try:
                    merged_gtf = run_stringtie_merge(
                        all_gtfs, temp_gtf, comp_dir, 
                        threads=config['tools']['stringtie']['threads']
                    )
                except Exception as e:
                    logging.warning(f"StringTie Merge failed: {e}. Using reference GTF instead.")
                    merged_gtf = temp_gtf
                    
                # rMATS
                rmats_dir = os.path.join(comp_dir, "rmats_out")
                run_rmats(
                    g1_bams, g2_bams, merged_gtf, rmats_dir, 
                    read_length=config['tools']['rmats']['read_length'],
                    threads=config['tools']['rmats']['threads']
                )
                
                # Peptide Generation
                step3_dir = os.path.join(comp_dir, "step3_peptide")
                candidates_csv = generate_peptides(
                    rmats_dir, temp_fasta, step3_dir, 
                    proteome_path=proteome_path,
                    fdr_cutoff=fdr_cutoff,
                    delta_psi_cutoff=dpsi_cutoff
                )
                
                if not candidates_csv:
                    logging.warning(f"No peptides generated for {comp_name}.")
                    continue
                    
                # Prediction
                step4_dir = os.path.join(comp_dir, "step4_prediction")
                ensure_dir(step4_dir)
                hlas = config['prediction']['hla_alleles']
                from src.step4_prediction import prepare_peptides
                peptides_df = prepare_peptides(candidates_csv, lengths=config.get('peptide', {}).get('lengths', [9, 10, 11]))
                
                if peptides_df.empty:
                    logging.warning(f"No valid kmers generated for {comp_name}.")
                    continue
                    
                netmhc_res = run_netmhcpan(
                    peptides_df, hlas, step4_dir, 
                    tool_path=config['prediction'].get('netmhcpan_path', 'netMHCpan')
                )
                
                if config['prediction'].get('mhcflurry_enabled', False):
                    mhcflurry_res = run_mhcflurry(peptides_df, hlas, step4_dir)
                else:
                    mhcflurry_res = None
                    
                final_file = combine_predictions(candidates_csv, netmhc_res, mhcflurry_res, step4_dir, rank_cutoff=rank_cutoff)
                logging.info(f"Comparison {comp_name} completed. Results: {final_file}")

        else:
            logging.info("No comparisons defined. Pipeline finished early as there are no groups to compare.")

    logging.info("All processing completed.")

if __name__ == "__main__":
    main()
