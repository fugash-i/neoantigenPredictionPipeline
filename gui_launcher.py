import tkinter as tk
from tkinter import ttk, filedialog, messagebox
import subprocess
import os
import yaml
import glob
import logging

# Ensure project paths are resolved correctly
PROJECT_ROOT = os.path.abspath(os.path.dirname(__file__))

def get_relative_path(target_path, base_path):
    """プロジェクトルートからの相対パスに変換（Docker環境下での適応度を高めるため）"""
    if not target_path: return ""
    try:
        if os.path.isabs(target_path):
            return target_path # Keep absolute paths for references outside project
        return os.path.relpath(target_path, base_path)
    except ValueError:
        return target_path

class NeoantigenLauncher(tk.Tk):
    def __init__(self):
        super().__init__()
        self.title("Neoantigen Pipeline Launcher")
        self.geometry("700x550")
        
        # 変数の初期化
        self.init_variables()
        self.create_widgets()
        
    def init_variables(self):
        # Input / Output
        self.input_mode = tk.StringVar(value="sra")
        self.input_dir = tk.StringVar()
        self.sra_id = tk.StringVar(value="SRR_EXAMPLE_01")
        self.group1_ids = tk.StringVar(value="")
        self.group2_ids = tk.StringVar(value="")
        self.output_dir = tk.StringVar(value="./results")
        
        # References
        self.genome_index = tk.StringVar(value="/data/references/grch38/genome_index")
        self.fasta = tk.StringVar(value="/data/references/grch38/genome.fa")
        self.gtf = tk.StringVar(value="/data/references/grch38/annotation.gtf")
        self.proteome = tk.StringVar(value="/data/references/grch38/proteome.fa")
        
        # Tools
        self.hisat_threads = tk.IntVar(value=8)
        self.stringtie_threads = tk.IntVar(value=8)
        self.rmats_threads = tk.IntVar(value=8)
        self.rmats_read_len = tk.IntVar(value=100)
        self.min_tpm = tk.DoubleVar(value=1.0)
        
        # Prediction
        self.pep_lengths = tk.StringVar(value="9, 10, 11")
        self.hla_alleles = tk.StringVar(value="HLA-A02:01, HLA-B07:02")
        self.netmhc_path = tk.StringVar(value="/usr/local/bin/netMHCpan")
        self.use_mhcflurry = tk.BooleanVar(value=True)
        
        # Filters
        self.fdr = tk.DoubleVar(value=0.05)
        self.dpsi = tk.DoubleVar(value=0.1)
        self.rank = tk.DoubleVar(value=2.0)
        
        # Exec
        self.dry_run = tk.BooleanVar(value=False)

    def create_widgets(self):
        notebook = ttk.Notebook(self)
        notebook.pack(fill='both', expand=True, padx=10, pady=10)
        
        # --- TAB 1: Input & Output ---
        tab_io = ttk.Frame(notebook)
        notebook.add(tab_io, text="入力と出力")
        self.build_io_tab(tab_io)

        # --- TAB 2: References ---
        tab_ref = ttk.Frame(notebook)
        notebook.add(tab_ref, text="リファレンス")
        self.build_ref_tab(tab_ref)

        # --- TAB 3: Tool Settings ---
        tab_tools = ttk.Frame(notebook)
        notebook.add(tab_tools, text="ツール設定")
        self.build_tools_tab(tab_tools)

        # --- TAB 4: Prediction ---
        tab_pred = ttk.Frame(notebook)
        notebook.add(tab_pred, text="予測設定")
        self.build_pred_tab(tab_pred)

        # --- TAB 5: Filters ---
        tab_filters = ttk.Frame(notebook)
        notebook.add(tab_filters, text="フィルタ")
        self.build_filters_tab(tab_filters)
        
        # --- Bottom Buttons ---
        btn_frame = ttk.Frame(self)
        btn_frame.pack(fill='x', padx=10, pady=10)
        
        ttk.Button(btn_frame, text="設定をロード", command=self.load_config).pack(side=tk.LEFT, padx=5)
        ttk.Button(btn_frame, text="設定を保存", command=self.save_config).pack(side=tk.LEFT, padx=5)
        
        tk.Checkbutton(btn_frame, text="Dry Run (外部ツールスキップ)", variable=self.dry_run).pack(side=tk.LEFT, padx=15)
        
        btn_run = tk.Button(btn_frame, text="▶ パイプライン実行", bg="#4CAF50", fg="black", font=("", 14, "bold"), command=self.run_pipeline)
        btn_run.pack(side=tk.RIGHT, padx=5)

    def build_io_tab(self, parent):
        row = 0
        ttk.Label(parent, text="入力モード:").grid(row=row, column=0, sticky='w', padx=5, pady=5)
        ttk.Radiobutton(parent, text="SRA (SRR番号を指定)", variable=self.input_mode, value="sra", command=self.toggle_input).grid(row=row, column=1, sticky='w')
        ttk.Radiobutton(parent, text="FastQ (ディレクトリを指定)", variable=self.input_mode, value="fastq", command=self.toggle_input).grid(row=row, column=2, sticky='w')
        
        row += 1
        self.sra_label = ttk.Label(parent, text="SRA ID (カンマ区切り):")
        self.sra_label.grid(row=row, column=0, sticky='w', padx=5, pady=5)
        self.sra_entry = ttk.Entry(parent, textvariable=self.sra_id, width=30)
        self.sra_entry.grid(row=row, column=1, columnspan=2, sticky='w', padx=5)
        
        row += 1
        self.fq_label = ttk.Label(parent, text="FastQ ディレクトリ:")
        self.fq_entry = ttk.Entry(parent, textvariable=self.input_dir, width=40)
        self.fq_btn = ttk.Button(parent, text="参照", command=lambda: self.browse_dir(self.input_dir))
        
        row += 1
        ttk.Label(parent, text="--- 比較グループ構成 (rMATS用, 任意) ---").grid(row=row, column=0, columnspan=4, sticky='w', padx=5, pady=(15, 5))
        
        row += 1
        self.g1_label = ttk.Label(parent, text="グループ1 (カンマ区切り):")
        self.g1_label.grid(row=row, column=0, sticky='w', padx=5, pady=2)
        self.g1_entry = ttk.Entry(parent, textvariable=self.group1_ids, width=30)
        self.g1_entry.grid(row=row, column=1, columnspan=2, sticky='w', padx=5)

        row += 1
        self.g2_label = ttk.Label(parent, text="グループ2 (カンマ区切り):")
        self.g2_label.grid(row=row, column=0, sticky='w', padx=5, pady=2)
        self.g2_entry = ttk.Entry(parent, textvariable=self.group2_ids, width=30)
        self.g2_entry.grid(row=row, column=1, columnspan=2, sticky='w', padx=5)
        
        row += 1
        ttk.Label(parent, text="出力ディレクトリ:").grid(row=row, column=0, sticky='w', padx=5, pady=15)
        ttk.Entry(parent, textvariable=self.output_dir, width=40).grid(row=row, column=1, columnspan=2, sticky='w', padx=5)
        ttk.Button(parent, text="参照", command=lambda: self.browse_dir(self.output_dir)).grid(row=row, column=3)
        self.toggle_input()

    def toggle_input(self):
        if self.input_mode.get() == "sra":
            self.sra_label.grid()
            self.sra_entry.grid()
            self.fq_label.grid_remove()
            self.fq_entry.grid_remove()
            self.fq_btn.grid_remove()
        else:
            self.sra_label.grid_remove()
            self.sra_entry.grid_remove()
            # FastQ is shown row=2
            self.fq_label.grid(row=2, column=0, sticky='w', padx=5, pady=5)
            self.fq_entry.grid(row=2, column=1, columnspan=2, sticky='w', padx=5)
            self.fq_btn.grid(row=2, column=3)

    def build_ref_tab(self, parent):
        fields = [
            ("HISAT2 Genome Index", self.genome_index),
            ("Genome FASTA", self.fasta),
            ("Annotation GTF", self.gtf),
            ("Reference Proteome", self.proteome)
        ]
        for i, (label, var) in enumerate(fields):
            ttk.Label(parent, text=label+":").grid(row=i, column=0, sticky='w', padx=5, pady=10)
            ttk.Entry(parent, textvariable=var, width=50).grid(row=i, column=1, padx=5)
            ttk.Button(parent, text="参照", command=lambda v=var: self.browse_file(v)).grid(row=i, column=2, padx=5)

    def build_tools_tab(self, parent):
        ttk.Label(parent, text="HISAT2 Threads:").grid(row=0, column=0, sticky='w', padx=5, pady=5)
        ttk.Spinbox(parent, from_=1, to=32, textvariable=self.hisat_threads, width=5).grid(row=0, column=1, sticky='w')

        ttk.Label(parent, text="StringTie Threads:").grid(row=1, column=0, sticky='w', padx=5, pady=5)
        ttk.Spinbox(parent, from_=1, to=32, textvariable=self.stringtie_threads, width=5).grid(row=1, column=1, sticky='w')

        ttk.Label(parent, text="rMATS Threads:").grid(row=2, column=0, sticky='w', padx=5, pady=5)
        ttk.Spinbox(parent, from_=1, to=32, textvariable=self.rmats_threads, width=5).grid(row=2, column=1, sticky='w')

        ttk.Label(parent, text="rMATS Read Length:").grid(row=3, column=0, sticky='w', padx=5, pady=5)
        ttk.Spinbox(parent, from_=50, to=300, textvariable=self.rmats_read_len, width=5).grid(row=3, column=1, sticky='w')

        ttk.Label(parent, text="Min Expression TPM:").grid(row=4, column=0, sticky='w', padx=5, pady=5)
        ttk.Entry(parent, textvariable=self.min_tpm, width=10).grid(row=4, column=1, sticky='w')

    def build_pred_tab(self, parent):
        ttk.Label(parent, text="ペプチド長 (カンマ区切り):").grid(row=0, column=0, sticky='w', padx=5, pady=10)
        ttk.Entry(parent, textvariable=self.pep_lengths, width=20).grid(row=0, column=1, sticky='w')

        ttk.Label(parent, text="HLAアレル (カンマ区切り):").grid(row=1, column=0, sticky='w', padx=5, pady=10)
        ttk.Entry(parent, textvariable=self.hla_alleles, width=40).grid(row=1, column=1, sticky='w')

        ttk.Label(parent, text="netMHCpan パス:").grid(row=2, column=0, sticky='w', padx=5, pady=10)
        ttk.Entry(parent, textvariable=self.netmhc_path, width=40).grid(row=2, column=1, sticky='w')

        ttk.Checkbutton(parent, text="MHCflurry を有効にする", variable=self.use_mhcflurry).grid(row=3, column=0, columnspan=2, sticky='w', padx=5, pady=10)

    def build_filters_tab(self, parent):
        ttk.Label(parent, text="FDR 閾値 (rMATS):").grid(row=0, column=0, sticky='w', padx=5, pady=10)
        ttk.Entry(parent, textvariable=self.fdr, width=10).grid(row=0, column=1, sticky='w')

        ttk.Label(parent, text="Delta PSI 閾値 (rMATS):").grid(row=1, column=0, sticky='w', padx=5, pady=10)
        ttk.Entry(parent, textvariable=self.dpsi, width=10).grid(row=1, column=1, sticky='w')

        ttk.Label(parent, text="Binding Affinity % Rank カットオフ:").grid(row=2, column=0, sticky='w', padx=5, pady=10)
        ttk.Entry(parent, textvariable=self.rank, width=10).grid(row=2, column=1, sticky='w')

    def browse_dir(self, var):
        d = filedialog.askdirectory()
        if d: var.set(d)
        
    def browse_file(self, var):
        f = filedialog.askopenfilename()
        if f: var.set(f)

    def generate_config_dict(self):
        # Samples parsing based on mode
        samples = []
        if self.input_mode.get() == "sra":
            raw_sras = self.sra_id.get().split(',')
            for s in raw_sras:
                s_clean = s.strip()
                if s_clean:
                    samples.append({"sample_id": s_clean})
        elif self.input_mode.get() == "fastq":
            d = self.input_dir.get()
            if os.path.isdir(d):
                r1s = glob.glob(os.path.join(d, "*_R1*.f*q*")) + glob.glob(os.path.join(d, "*_1.f*q*"))
                for r1 in r1s:
                    r2 = r1.replace("_R1", "_R2").replace("_1.f", "_2.f")
                    if os.path.exists(r2):
                        sid = os.path.basename(r1).split("_R1")[0].split("_1.")[0]
                        samples.append({"sample_id": sid, "r1": r1, "r2": r2})

        lengths = [int(x.strip()) for x in self.pep_lengths.get().split(",") if x.strip().isdigit()]
        hlas = [x.strip() for x in self.hla_alleles.get().split(",") if x.strip()]

        comparisons = []
        g1 = [x.strip() for x in self.group1_ids.get().split(",") if x.strip()]
        g2 = [x.strip() for x in self.group2_ids.get().split(",") if x.strip()]
        if g1 and g2:
            comparisons.append({
                "name": "Group1_vs_Group2",
                "group1": g1,
                "group2": g2
            })

        return {
            "project_name": "neoantigen_pipeline_gui",
            "output_directory": get_relative_path(self.output_dir.get(), PROJECT_ROOT),
            "input_mode": self.input_mode.get(),
            "samples": samples,
            "comparisons": comparisons,

            "references": {
                "genome_index": self.genome_index.get(),
                "fasta": self.fasta.get(),
                "gtf": self.gtf.get(),
                "proteome": self.proteome.get()
            },
            "tools": {
                "hisat2": {"threads": self.hisat_threads.get(), "dta": True},
                "stringtie": {"threads": self.stringtie_threads.get()},
                "rmats": {
                    "threads": self.rmats_threads.get(), 
                    "read_length": self.rmats_read_len.get(), 
                    "analysis_type": "U"
                },
                "min_expression_tpm": self.min_tpm.get()
            },
            "peptide": {"lengths": lengths},
            "prediction": {
                "hla_alleles": hlas,
                "netmhcpan_path": self.netmhc_path.get(),
                "mhcflurry_enabled": self.use_mhcflurry.get()
            },
            "filters": {
                "fdr_threshold": self.fdr.get(),
                "delta_psi_threshold": self.dpsi.get(),
                "binding_affinity_rank": self.rank.get()
            }
        }

    def save_config(self):
        file_path = filedialog.asksaveasfilename(
            defaultextension=".yaml",
            initialfile="my_config.yaml",
            title="設定を保存",
            filetypes=[("YAML", "*.yaml"), ("All", "*")]
        )
        if file_path:
            with open(file_path, 'w') as f:
                yaml.dump(self.generate_config_dict(), f, sort_keys=False)
            messagebox.showinfo("保存完了", f"設定を保存しました:\n{file_path}")

    def load_config(self):
        file_path = filedialog.askopenfilename(
            title="設定をロード",
            filetypes=[("YAML", "*.yaml *.yml"), ("All", "*")]
        )
        if not file_path: return
        
        try:
            with open(file_path, 'r') as f:
                data = yaml.safe_load(f)
                
            self.output_dir.set(data.get("output_directory", self.output_dir.get()))
            self.input_mode.set(data.get("input_mode", "sra"))
            
            samples = data.get("samples", [])
            if samples:
                # SRAの場合は複数IDを結合して表示
                sra_ids = [s.get("sample_id", "") for s in samples if "sample_id" in s]
                self.sra_id.set(", ".join(filter(None, sra_ids)))
                # FastQ dir requires deduction
                if self.input_mode.get() == "fastq" and "r1" in samples[0]:
                    self.input_dir.set(os.path.dirname(samples[0]["r1"]))
            self.toggle_input()
            
            comps = data.get("comparisons", [])
            if comps and len(comps) > 0:
                c = comps[0]
                self.group1_ids.set(", ".join(c.get("group1", [])))
                self.group2_ids.set(", ".join(c.get("group2", [])))
            else:
                self.group1_ids.set("")
                self.group2_ids.set("")
            
            refs = data.get("references", {})
            self.genome_index.set(refs.get("genome_index", ""))
            self.fasta.set(refs.get("fasta", ""))
            self.gtf.set(refs.get("gtf", ""))
            self.proteome.set(refs.get("proteome", ""))
            
            tools = data.get("tools", {})
            self.hisat_threads.set(tools.get("hisat2", {}).get("threads", 8))
            self.stringtie_threads.set(tools.get("stringtie", {}).get("threads", 8))
            self.rmats_threads.set(tools.get("rmats", {}).get("threads", 8))
            self.rmats_read_len.set(tools.get("rmats", {}).get("read_length", 100))
            self.min_tpm.set(tools.get("min_expression_tpm", 1.0))
            
            pep = data.get("peptide", {})
            self.pep_lengths.set(", ".join(map(str, pep.get("lengths", [9, 10, 11]))))
            
            pred = data.get("prediction", {})
            self.hla_alleles.set(", ".join(pred.get("hla_alleles", [])))
            self.netmhc_path.set(pred.get("netmhcpan_path", ""))
            self.use_mhcflurry.set(pred.get("mhcflurry_enabled", True))
            
            filters = data.get("filters", {})
            self.fdr.set(filters.get("fdr_threshold", 0.05))
            self.dpsi.set(filters.get("delta_psi_threshold", 0.1))
            self.rank.set(filters.get("binding_affinity_rank", 2.0))
            
            messagebox.showinfo("ロード完了", "設定を読み込みました。")
            
        except Exception as e:
            messagebox.showerror("エラー", f"設定の読み込みに失敗しました:\n{e}")

    def run_pipeline(self):
        tmp_config_path = os.path.join(PROJECT_ROOT, "config", ".tmp_gui_config.yaml")
        
        cfg = self.generate_config_dict()
        if not cfg["samples"]:
            messagebox.showerror("エラー", "解析対象のサンプルが見つかりません。入力設定を確認してください。")
            return
            
        with open(tmp_config_path, 'w') as f:
            yaml.dump(cfg, f, sort_keys=False)
            
        # Construct Docker command
        # volume mounts: Project root -> /app
        cmd = [
            "docker", "run", "--rm",
            "-v", f"{PROJECT_ROOT}:/app"
        ]
        
        # Need to mount reference files as well if they are outside PROJECT_ROOT
        refs = cfg.get("references", {})
        ref_paths = [refs.get("fasta"), refs.get("gtf"), refs.get("proteome"), refs.get("genome_index")]
        
        # Output dir support
        out_dir = self.output_dir.get()
        if out_dir:
            ref_paths.append(out_dir)

        # FastQ input dir support
        if cfg.get("input_mode") == "fastq":
            d = self.input_dir.get()
            if d:
                ref_paths.append(d)

        # Find unique common directories to mount
        mount_dirs = set()
        for rp in ref_paths:
            if rp and os.path.isabs(rp) and not rp.startswith(PROJECT_ROOT):
                # If it's a prefix like genome_index, we just take its dir
                # If it's a file, we take its dir, if it's already a dir, we take the dir
                if os.path.isdir(rp):
                    mount_dirs.add(rp)
                else:
                    mount_dirs.add(os.path.dirname(rp))

        for d in mount_dirs:
            cmd.extend(["-v", f"{d}:{d}"]) # Map same path inside container

        # Add environment vars to docker
        if self.dry_run.get():
            cmd.extend(["-e", "PIPELINE_DRY_RUN=1"])

        cmd.extend([
            "neoantigen-pipeline",
            "python", "main.py", "--config", f"config/.tmp_gui_config.yaml"
        ])
            
        try:
            result = subprocess.run(
                cmd,
                cwd=PROJECT_ROOT,
                check=True,
                capture_output=True,
                text=True,
            )
            messagebox.showinfo("成功", f"パイプラインが正常に完了しました。\nログは出力ディレクトリに保存されています。")
        except subprocess.CalledProcessError as e:
            messagebox.showerror("エラー", f"パイプラインが実行中にエラーで終了しました。詳細は出力先の pipeline.log を確認してください。\n\nStderr:\n{e.stderr}")
        finally:
            # Leave temp config for debugging? Or remove:
            # if os.path.exists(tmp_config_path): os.remove(tmp_config_path)
            pass

if __name__ == "__main__":
    app = NeoantigenLauncher()
    app.mainloop()
