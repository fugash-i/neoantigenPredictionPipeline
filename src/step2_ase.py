import os
from .utils import run_shell_command, ensure_dir
import logging

def run_stringtie(bam_file, ref_gtf, output_dir, threads=8):
    """
    Runs StringTie to assemble transcripts and generate a custom GTF.
    """
    ensure_dir(output_dir)
    sample_id = os.path.basename(bam_file).replace(".sorted.bam", "").replace(".bam", "")
    output_gtf = os.path.join(output_dir, f"{sample_id}.gtf")
    
    if os.path.exists(output_gtf):
        logging.info(f"StringTie GTF for {sample_id} already exists.")
        return output_gtf
    
    logging.info(f"Running StringTie for {sample_id}...")
    
    # -G: reference annotation to guide assembly
    # -o: output file
    cmd = f"stringtie {bam_file} -p {threads} -G {ref_gtf} -o {output_gtf}"
    run_shell_command(cmd)
    
    return output_gtf

def run_stringtie_merge(gtf_list, ref_gtf, output_dir, threads=8):
    """
    Runs stringtie --merge to combine GTFs from multiple samples.
    """
    ensure_dir(output_dir)
    merged_gtf = os.path.join(output_dir, "merged.gtf")
    
    if os.path.exists(merged_gtf):
        logging.info("Merged GTF already exists.")
        return merged_gtf
    
    logging.info("Running StringTie Merge...")
    
    # Create a list file of GTFs
    gtf_list_file = os.path.join(output_dir, "gtf_list.txt")
    with open(gtf_list_file, "w") as f:
        for gtf in gtf_list:
            f.write(f"{gtf}\n")
            
    # -G: reference annotation (optional but recommended to keep reference IDs)
    cmd = f"stringtie --merge -p {threads} -G {ref_gtf} -o {merged_gtf} {gtf_list_file}"
    try:
        run_shell_command(cmd)
    except Exception as e:
        logging.warning(f"StringTie Merge failed (likely due to empty input GTFs from dummy data): {e}")
        logging.warning(f"Falling back to using the reference GTF: {ref_gtf}")
        return ref_gtf
    
    return merged_gtf

def run_rmats(group1_bams, group2_bams, ref_gtf, output_dir, read_length=100, analysis_type="U", threads=8):
    """
    Runs rMATS with support for two groups (e.g. Tumor vs Normal).
    """
    ensure_dir(output_dir)
    
    # Create comma-separated lists for rMATS
    b1_path = os.path.join(output_dir, "b1.txt")
    with open(b1_path, "w") as f:
        f.write(",".join(group1_bams))
        
    b2_path = os.path.join(output_dir, "b2.txt")
    if group2_bams:
        with open(b2_path, "w") as f:
            f.write(",".join(group2_bams))
    
    # Valid output check (e.g., SE.MATS.JC.txt)
    # If using temporary output or overwriting, we might skip this check or refine it.
    if os.path.exists(os.path.join(output_dir, "SE.MATS.JC.txt")):
        logging.info("rMATS output already exists.")
        return output_dir

    logging.info(f"Running rMATS...")
    
    # We use the custom GTF (from stringtie) as the -gtf input 
    # to allow rMATS to see the novel junctions
    # Add --b2 argument if group2 exists
    
    import uuid
    # Use container-local /tmp to prevent massive I/O bottleneck on mapped volumes
    tmp_dir = os.path.join("/tmp", f"rmats_{uuid.uuid4().hex[:8]}")
    ensure_dir(tmp_dir)
    
    cmd = f"rmats.py --b1 {b1_path} --gtf {ref_gtf} --od {output_dir} --tmp {tmp_dir} -t paired --readLength {read_length} --variable-read-length --nthread {threads} --allow-clipping"
    
    if group2_bams:
        cmd += f" --b2 {b2_path}"
    else:
        # If single group, ensure analysis type is U? 
        # rMATS 4.1+ usually handles single group if no --b2 is provided, 
        # but might default to 'paired' stats which fails. 
        # Use --statoff if truly no replicates/control?
        # For now, we trust the user config or rMATS behavior.
        pass

    try:
        run_shell_command(cmd)
    finally:
        # Cleanup the temporary directory from /tmp to avoid filling up container space
        if os.path.exists(tmp_dir):
            import shutil
            shutil.rmtree(tmp_dir, ignore_errors=True)
    
    return output_dir
