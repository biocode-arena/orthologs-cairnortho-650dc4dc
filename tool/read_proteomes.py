"""Stream one tab-delimited genome number, identifier and sequence per protein."""
import sys
import tarfile


def fasta_rows(stream, species):
    prefix = str(species).encode("ascii") + b"\t"
    header = None
    residues = bytearray()
    for line in stream:
        if line.startswith(b">"):
            if header is not None:
                yield prefix + header + b"\t" + residues + b"\n"
            header = line[1:].decode("utf-8").split(None, 1)[0].encode("utf-8")
            residues.clear()
        else:
            residues.extend(b"".join(line.split()).upper())
    if header is not None:
        yield prefix + header + b"\t" + residues + b"\n"


def main():
    with tarfile.open(sys.argv[1], "r:") as archive:
        fasta = (m for m in archive if m.isfile() and m.name.endswith(".faa"))
        for species, member in enumerate(sorted(fasta, key=lambda m: m.name)):
            with archive.extractfile(member) as stream:
                sys.stdout.buffer.writelines(fasta_rows(stream, species))


if __name__ == "__main__":
    main()
