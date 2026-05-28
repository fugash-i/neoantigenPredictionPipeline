import os
import yaml
import logging
import subprocess
import subprocess
import gzip
import shutil
import tempfile
from contextlib import contextmanager

@contextmanager
def get_decompressed_file(file_path):
    """
    Context manager that yields a path to an uncompressed version of the file.
    If the file is a .gz, it decompresses it to a temporary file, yields the temp 
    file path, and then deletes the temp file when the context exits.
    If it's not a .gz, it simply yields the original file path.
    """
    if not file_path:
        yield file_path
        return
        
    if file_path.endswith('.gz'):
        # Create a temp file in the same directory as the original if possible, or system temp
        fd, temp_path = tempfile.mkstemp(suffix=file_path.replace('.gz', '').split('/')[-1])
        try:
            logging.info(f"Temporarily decompressing {file_path} to {temp_path} for tool compatibility...")
            with gzip.open(file_path, 'rb') as f_in:
                with open(temp_path, 'wb') as f_out:
                    shutil.copyfileobj(f_in, f_out)
            yield temp_path
        finally:
            os.close(fd)
            if os.path.exists(temp_path):
                os.remove(temp_path)
    else:
        yield file_path
def setup_logging(log_file=None):
    """Sets up the logging configuration."""
    logger = logging.getLogger()
    logger.setLevel(logging.INFO)
    
    # Remove existing handlers to avoid duplicates if called multiple times
    for handler in logger.handlers[:]:
        logger.removeHandler(handler)
        
    formatter = logging.Formatter('%(asctime)s - %(levelname)s - %(message)s')
    
    # Stream Handler (Stdout)
    ch = logging.StreamHandler()
    ch.setFormatter(formatter)
    logger.addHandler(ch)
    
    # File Handler
    if log_file:
        fh = logging.FileHandler(log_file)
        fh.setFormatter(formatter)
        logger.addHandler(fh)

def load_config(config_path):
    """Loads the YAML configuration file."""
    if not os.path.exists(config_path):
        raise FileNotFoundError(f"Config file not found: {config_path}")
    
    with open(config_path, 'r') as f:
        config = yaml.safe_load(f)
    return config

def ensure_dir(path):
    """Ensures that a directory exists."""
    if not os.path.exists(path):
        os.makedirs(path)
        logging.info(f"Created directory: {path}")

def run_shell_command(cmd, cwd=None):
    """Executes a shell command and logs the output."""
    logging.info(f"Running command: {cmd}")
    try:
        result = subprocess.run(
            cmd, 
            shell=True, 
            check=True, 
            stdout=subprocess.PIPE, 
            stderr=subprocess.PIPE,
            cwd=cwd,
            text=True
        )
        logging.info(f"Command successful.")
        return result.stdout
    except subprocess.CalledProcessError as e:
        logging.error(f"Command failed with return code {e.returncode}")
        logging.error(f"STDOUT: {e.stdout}")
        logging.error(f"STDERR: {e.stderr}")
        raise e
