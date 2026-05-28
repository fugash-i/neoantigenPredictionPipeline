import os
import glob
from .utils import run_shell_command, ensure_dir
import logging

def fetch_sra_data(sample_id, output_dir):
    """
    Fetches SRA data using fasterq-dump.
    Returns paths to R1 and R2 fastq files.
    """
    ensure_dir(output_dir)
    logging.info(f"Fetching SRA data for {sample_id}...")
    
    # Check if files already exist
    r1_pattern = os.path.join(output_dir, f"{sample_id}*1.fastq*")
    r2_pattern = os.path.join(output_dir, f"{sample_id}*2.fastq*")
    
    if glob.glob(r1_pattern):
        logging.info(f"Files for {sample_id} already exist. Skipping download.")
        return sorted(glob.glob(r1_pattern))[0], sorted(glob.glob(r2_pattern))[0]

    import time
    max_retries = 3
    for attempt in range(1, max_retries + 1):
        try:
            # prefetch is more robust against network errors than fasterq-dump alone
            prefetch_cmd = f"prefetch {sample_id} -O {output_dir}"
            run_shell_command(prefetch_cmd)
            
            # Run fasterq-dump on the prefetched data
            # --split-files for paired-end
            # -t /tmp to construct temp files inside the fast container-local filesystem instead of mounted volume
            sra_target = os.path.join(output_dir, sample_id)
            if not os.path.exists(sra_target):
                sra_target = sample_id  # Fallback to accession if prefetch layout varies

            cmd = f"fasterq-dump --split-files {sra_target} -O {output_dir} -e 8 -t /tmp" 
            run_shell_command(cmd)
            break
        except Exception as e:
            logging.warning(f"Download attempt {attempt}/{max_retries} failed for {sample_id}: {e}")
            if attempt == max_retries:
                logging.error(f"All {max_retries} attempts failed for {sample_id}.")
                raise
            time.sleep(10)  # Wait before retrying
    
    # Re-check files
    r1_files = sorted(glob.glob(os.path.join(output_dir, f"{sample_id}*1.fastq")))
    r2_files = sorted(glob.glob(os.path.join(output_dir, f"{sample_id}*2.fastq")))
    
    if not r1_files or not r2_files:
         raise FileNotFoundError(f"fasterq-dump failed to produce paired files for {sample_id}")

    return r1_files[0], r2_files[0]

def run_mapping(sample_id, r1, r2, ref_index, output_dir, threads=8, dta=True):
    """
    Runs HISAT2 mapping.
    """
    ensure_dir(output_dir)
    
    sorted_bam_file = os.path.join(output_dir, f"{sample_id}.sorted.bam")
    
    if os.path.exists(sorted_bam_file):
        logging.info(f"Sorted BAM for {sample_id} already exists. Skipping mapping.")
        return sorted_bam_file

    logging.info(f"Running HISAT2 and SAMtools sort mapping pipeline for {sample_id}...")
    
    dta_flag = "--dta" if dta else ""
    
    # Run HISAT2 piped directly into samtools sort
    # This avoids writing massive SAM files across slow Docker external volume mounts (huge I/O bottleneck)
    # The temporary sorting files are stored in the fast container-local /tmp filesystem
    cmd = (
        f"hisat2 -p {threads} {dta_flag} -x {ref_index} -1 {r1} -2 {r2} | "
        f"samtools sort -@ {threads} -T /tmp/{sample_id} -o {sorted_bam_file} -"
    )
    run_shell_command(cmd)
    
    # Index
    logging.info(f"Indexing BAM for {sample_id}...")
    cmd_index = f"samtools index {sorted_bam_file}"
    run_shell_command(cmd_index)
        
    return sorted_bam_file
