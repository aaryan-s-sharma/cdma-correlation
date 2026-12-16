import subprocess, sys, glob, os
os.chdir(os.path.join(os.path.dirname(os.path.abspath(__file__)), "scripts"))
for s in sorted(glob.glob("0*.py")):
    print(f"\n=== {s} ===")
    subprocess.run([sys.executable, s], check=True)
