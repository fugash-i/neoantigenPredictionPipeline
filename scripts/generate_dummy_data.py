import os
import gzip
import random

def generate_fasta(filename, seq_id, seq_len=10000):
    """シンプルなランダムDNA配列のFASTAファイルを生成"""
    bases = ['A', 'C', 'G', 'T']
    
    # 簡単なスプライシングサイト(GT-AG)を意図的にいくつか埋め込むためのシード配列
    seq = "".join([random.choice(bases) for _ in range(seq_len)])
    
    with open(filename, 'w') as f:
        f.write(f">{seq_id}\n")
        # 80文字ずつ折り返し
        for i in range(0, len(seq), 80):
            f.write(seq[i:i+80] + "\n")
    return seq

def generate_gtf(filename, seq_id):
    """ダミーのGTFファイルを生成 (2つのエクソンを持つ1つのTranscript)"""
    with open(filename, 'w') as f:
        f.write(f'##description: test GTF\n')
        # gene
        f.write(f'{seq_id}\ttest\tgene\t1000\t5000\t.\t+\t.\tgene_id "GENE1"; gene_name "TEST_GENE";\n')
        # transcript
        f.write(f'{seq_id}\ttest\ttranscript\t1000\t5000\t.\t+\t.\tgene_id "GENE1"; transcript_id "TX1"; gene_name "TEST_GENE";\n')
        # exon 1
        f.write(f'{seq_id}\ttest\texon\t1000\t1500\t.\t+\t.\tgene_id "GENE1"; transcript_id "TX1"; exon_number "1";\n')
        # exon 2
        f.write(f'{seq_id}\ttest\texon\t4000\t5000\t.\t+\t.\tgene_id "GENE1"; transcript_id "TX1"; exon_number "2";\n')
        
        # start/stop codon CDS
        f.write(f'{seq_id}\ttest\tCDS\t1100\t1500\t.\t+\t0\tgene_id "GENE1"; transcript_id "TX1"; exon_number "1";\n')
        f.write(f'{seq_id}\ttest\tCDS\t4000\t4900\t.\t+\t1\tgene_id "GENE1"; transcript_id "TX1"; exon_number "2";\n')
        f.write(f'{seq_id}\ttest\tstart_codon\t1100\t1102\t.\t+\t0\tgene_id "GENE1"; transcript_id "TX1"; exon_number "1";\n')
        f.write(f'{seq_id}\ttest\tstop_codon\t4901\t4903\t.\t+\t0\tgene_id "GENE1"; transcript_id "TX1"; exon_number "2";\n')

def generate_proteome(filename):
    """ダミーのプロテオーム配列を作成"""
    # 本当は塩基から翻訳すべきだが、形式だけ合わせる
    seq = "".join([random.choice("ACDEFGHIKLMNPQRSTVWY") for _ in range(200)])
    with open(filename, 'w') as f:
        f.write(f">ENSP00000000001.1 transcript_id:TX1 gene_id:GENE1\n")
        f.write(f"{seq}\n")

def generate_fastq(filename, num_reads=1000, read_len=150):
    """ダミーのFastq.gzを生成"""
    bases = ['A', 'C', 'G', 'T']
    qual = "I" * read_len # dummy standard quality
    
    with gzip.open(filename, 'wt') as f:
        for i in range(num_reads):
            seq = "".join([random.choice(bases) for _ in range(read_len)])
            f.write(f"@READ_{i}_1\n{seq}\n+\n{qual}\n")

if __name__ == "__main__":
    base_dir = "."
    ref_dir = os.path.join(base_dir, "data", "test_ref")
    sample_dir = os.path.join(base_dir, "data", "test_samples")
    
    os.makedirs(ref_dir, exist_ok=True)
    os.makedirs(sample_dir, exist_ok=True)
    
    print("Generating reference FASTA...")
    generate_fasta(os.path.join(ref_dir, "test_genome.fa"), "chr1_test")
    
    print("Generating reference GTF...")
    generate_gtf(os.path.join(ref_dir, "test_annotation.gtf"), "chr1_test")
    
    print("Generating simple proteome...")
    generate_proteome(os.path.join(ref_dir, "test_proteome.fa"))
    
    print("Generating FASTQ R1/R2...")
    generate_fastq(os.path.join(sample_dir, "sample_A_R1.fastq.gz"), num_reads=5000)
    generate_fastq(os.path.join(sample_dir, "sample_A_R2.fastq.gz"), num_reads=5000)
    
    print("Dummy data creation complete!")
