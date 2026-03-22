#!/usr/bin/env python3

import subprocess
import sys
from pathlib import Path

def run_command(cmd):
    
    result = subprocess.run(cmd, shell=True)
    
    if result.returncode != 0:
        sys.exit(1)
    else:
        pass

def main():
    run_command("python3 load_data.py")
    
    run_command("python3 analysis.py")

if __name__ == "__main__":
    main()