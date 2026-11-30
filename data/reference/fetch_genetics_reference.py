"""Export aggregate EUR counts from the 1000 Genomes Phase 3 panel."""

import argparse
import csv
import json
from collections import Counter
from pathlib import Path
from urllib.request import urlopen

PANEL = (
    "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/"
    "integrated_call_samples_v3.20130502.ALL.panel"
)
ENSEMBL = "https://grch37.rest.ensembl.org/variation/human"
BLOCK_17Q21 = (
    ("rs7216389", "T"),
    ("rs9303277", "C"),
    ("rs11557467", "G"),
    ("rs12936231", "C"),
    ("rs2290400", "T"),
)
VARIANTS = dict(
    BLOCK_17Q21
    + (
        ("rs6967330", "A"),
        ("rs1342326", "C"),
        ("rs3771166", "G"),
    )
)


def fetch(url):
    with urlopen(url, timeout=45) as response:
        return response.read().decode("utf-8")


def write_csv(path, header, rows):
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, lineterminator="\n")
        writer.writerow(header)
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=Path(__file__).resolve().parent)
    output = parser.parse_args().output_dir
    panel = csv.DictReader(fetch(PANEL).splitlines(), delimiter="\t")
    samples = sorted(row["sample"] for row in panel if row["super_pop"] == "EUR")
    if len(set(samples)) != 503 or len(samples) != 503:
        raise ValueError("Unexpected 1000 Genomes Phase 3 EUR panel")

    rows = []
    phased = {}
    for variant, counted_allele in VARIANTS.items():
        url = f"{ENSEMBL}/{variant}?content-type=application/json;pops=1;genotypes=1"
        record = json.loads(fetch(url))
        mapping, = (
            entry
            for entry in record["mappings"]
            if entry["assembly_name"] == "GRCh37" and entry["strand"] == 1
        )
        prefix = "1000GENOMES:phase_3:"
        genotypes = {
            row["sample"].removeprefix(prefix): row["genotype"]
            for row in record["genotypes"]
            if row["sample"].startswith(prefix)
        }
        alleles = [genotypes[sample].split("|") for sample in samples]
        allele_counts = Counter(allele for pair in alleles for allele in pair)
        population_counts = {
            row["allele"]: row["allele_count"]
            for row in record["populations"]
            if row["population"] == "1000GENOMES:phase_3:EUR"
        }
        if (
            any(len(pair) != 2 for pair in alleles)
            or dict(allele_counts) != population_counts
            or len(allele_counts) != 2
            or counted_allele not in allele_counts
        ):
            raise ValueError(f"Unexpected allele counts or phase for {variant}")
        other_allele, = allele_counts.keys() - {counted_allele}
        dosages = Counter(pair.count(counted_allele) for pair in alleles)
        rows.append(
            (
                variant,
                mapping["seq_region_name"],
                mapping["start"],
                other_allele,
                counted_allele,
                len(samples),
                allele_counts[counted_allele],
                dosages[0],
                dosages[1],
                dosages[2],
            )
        )
        phased[variant] = [int(allele == counted_allele) for pair in alleles for allele in pair]

    block_variants = [variant for variant, _ in BLOCK_17Q21]
    haplotypes = Counter(zip(*(phased[variant] for variant in block_variants), strict=True))
    ordered_haplotypes = sorted(
        haplotypes.items(),
        key=lambda item: (-item[1], item[0]),
    )
    haplotype_header = tuple(f"{variant}_{allele}" for variant, allele in BLOCK_17Q21) + (
        "reference_count",
    )

    output.mkdir(parents=True, exist_ok=True)
    write_csv(
        output / "1000g_phase3_eur_genotypes.csv",
        (
            "variant",
            "chromosome",
            "position_grch37",
            "other_allele",
            "counted_allele",
            "n_diploid",
            "counted_allele_copies",
            "n_0",
            "n_1",
            "n_2",
        ),
        rows,
    )
    write_csv(
        output / "1000g_phase3_eur_haplotypes.csv",
        haplotype_header,
        [(*bits, count) for bits, count in ordered_haplotypes],
    )


if __name__ == "__main__":
    main()
