"""Memory and time of `cast mask` on a synthetic 7 Mb genome at 200x (issue 83).

The pileup (about 4.2 GB of text) is made on the fly and piped in, so it never
touches the disk. Prints the peak memory of the cast process (Linux ru_maxrss)
and the wall time. Usage, after `cargo build --release`:

    python3 scripts/mask_memory_check.py [path/to/cast] [work_dir]
"""
import os
import random
import resource
import subprocess
import sys
import tempfile
import time

LENGTH, DEPTH = 7_000_000, 200


def main():
    cast = sys.argv[1] if len(sys.argv) > 1 else "target/release/cast"
    work = sys.argv[2] if len(sys.argv) > 2 else tempfile.mkdtemp()
    rng = random.Random(1)
    seq = "".join(rng.choice("ACGT") for _ in range(LENGTH))
    asm = os.path.join(work, "big.fa")
    with open(asm, "w") as fh:
        fh.write(">big\n")
        for i in range(0, LENGTH, 80):
            fh.write(seq[i:i + 80] + "\n")
    bases = ".," * 95 + "Tt" * 5  # 190 assembly-base reads, 10 others
    quals = "?" * DEPTH
    out_path, err_path = os.path.join(work, "stdout.txt"), os.path.join(work, "stderr.txt")
    t0 = time.time()
    with open(out_path, "w") as so, open(err_path, "w") as se:
        proc = subprocess.Popen(
            [cast, "mask", "--assembly", asm, "--pileup", "/dev/stdin",
             "-o", os.path.join(work, "big.masked.fa"), "--report", os.path.join(work, "big.tsv")],
            stdin=subprocess.PIPE, stdout=so, stderr=se)
        for i, b in enumerate(seq):
            proc.stdin.write(f"big\t{i + 1}\t{b}\t{DEPTH}\t{bases}\t{quals}\n".encode())
        proc.stdin.close()
        proc.wait()
    stdout, stderr = open(out_path).read(), open(err_path).read()
    if proc.returncode != 0:
        sys.exit(stderr)
    # This process writes the pileup itself, so RUSAGE_CHILDREN is cast alone.
    peak_mb = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss / 1024
    print(stdout, end="")
    print(f"peak_memory_mb\t{peak_mb:.1f}")
    print(f"wall_seconds\t{time.time() - t0:.0f}")


if __name__ == "__main__":
    main()
