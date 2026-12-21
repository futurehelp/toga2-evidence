"""Build the README's two synthetic input sets. No external dependencies."""
from pathlib import Path
from struct import pack
from zipfile import ZipFile, ZipInfo


def query(masked: bool) -> bytes:
    """One little-endian UCSC 2bit sequence named q. A single N block is optional."""
    size = 300 if masked else 200
    header = pack("<4I", 0x1A412743, 0, 1, 0)
    index = b"\x01q" + pack("<I", 22)
    n_blocks = pack("<3I", 1, 100, 100) if masked else pack("<I", 0)
    # No soft masks, reserved field zero, packed TCAG repeats.
    return header + index + pack("<I", size) + n_blocks + bytes(8) + b"\x1b" * (size // 4)


def build(path: Path) -> None:
    inputs = {"reference.bed": (
        "ref\t0\t100\tLEFT\t0\t+\t0\t100\t0\t1\t100,\t0,\n"
        "ref\t100\t200\tTARGET\t0\t+\t100\t200\t0\t2\t40,40,\t0,60,\n"
        "ref\t200\t300\tRIGHT\t0\t+\t200\t300\t0\t1\t100,\t0,\n"
    )}
    rows = ["sample\tsummary\tbed\tchain\tquery_2bit\tleft\ttarget\tright"]
    for sample, gap, status in [("masked", 100, "M"), ("empty", 0, "L")]:
        inputs[f"{sample}.2bit"] = query(gap > 0)
        inputs[f"{sample}.chain"] = (
            f"chain 10 ref 300 + 0 300 q {200 + gap} + 0 {200 + gap} 1\n"
            f"100\t100\t{gap}\n100\n"
        )
        # Supplied labels illustrate the format. No TOGA2 inference is run here.
        inputs[f"{sample}.tsv"] = (
            "level\tentry\tstatus\n"
            f"TRANSCRIPT\tTARGET\t{status}\nPROJECTION\tTARGET#1\t{status}\n"
        )
        rows.append(f"{sample}\t{sample}.tsv\treference.bed\t{sample}.chain\t"
                    f"{sample}.2bit\tLEFT\tTARGET\tRIGHT")
    inputs["runs.tsv"] = "\n".join(rows) + "\n"
    with ZipFile(path, "w") as archive:
        for name, content in inputs.items():
            info = ZipInfo("paired-controls/" + name)
            info.create_system = 3
            info.external_attr = 0o100644 << 16
            archive.writestr(info, content)


if __name__ == "__main__":
    build(Path(__file__).with_name("paired-controls.zip"))
