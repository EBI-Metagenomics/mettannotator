#!/usr/bin/env python3

# Copyright 2026 EMBL - European Bioinformatics Institute
#
# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
# http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.

"""
Turn the hmmsearch --domtblout output of a genome's proteins against KOfam into KEGG orthology
(KO) assignments.

hmmsearch runs with --cut_ga, so every reported domain already passes the KO's own score
thresholds, which the KOfam database preparation writes into each profile as gathering cut-offs.
This script is written following the process in the MGnify assembly analysis pipeline; every reported
domain counts, and a protein can have several KOs.

Writes, for <prefix>:
    <prefix>_kos_per_protein.tsv   protein_id <tab> KOs (comma-separated, sorted)
    <prefix>_ko_summary.tsv        ko <tab> description <tab> proteins (most frequent first)
    <prefix>_kos.txt               the genome's KOs, comma-separated, for give_completeness --input-list
"""

import argparse
import csv
from collections import defaultdict


def load_kos_per_protein(domtblout):
    """{protein_id: {KO, ...}} from hmmsearch --domtblout (column 1 protein, column 4 KO)."""
    kos_per_protein = defaultdict(set)
    with open(domtblout) as file_in:
        for line in file_in:
            if line.startswith("#") or not line.strip():
                continue
            fields = line.split(maxsplit=4)
            kos_per_protein[fields[0]].add(fields[3])
    return kos_per_protein


def load_ko_descriptions(ko_list):
    """{KO: definition} from the KOfam ko_list file."""
    with open(ko_list) as file_in:
        return {
            row["knum"]: row["definition"]
            for row in csv.DictReader(file_in, delimiter="\t")
        }


def main(domtblout, ko_list, prefix):
    kos_per_protein = load_kos_per_protein(domtblout)
    descriptions = load_ko_descriptions(ko_list)

    proteins_per_ko = defaultdict(int)
    for kos in kos_per_protein.values():
        for ko in kos:
            proteins_per_ko[ko] += 1

    with open(f"{prefix}_kos_per_protein.tsv", "w", newline="") as file_out:
        writer = csv.writer(file_out, delimiter="\t", lineterminator="\n")
        writer.writerow(["protein_id", "kos"])
        for protein in sorted(kos_per_protein):
            writer.writerow([protein, ",".join(sorted(kos_per_protein[protein]))])

    with open(f"{prefix}_ko_summary.tsv", "w", newline="") as file_out:
        writer = csv.writer(file_out, delimiter="\t", lineterminator="\n")
        writer.writerow(["ko", "description", "proteins"])
        for ko in sorted(proteins_per_ko, key=lambda k: (-proteins_per_ko[k], k)):
            writer.writerow([ko, descriptions.get(ko, ""), proteins_per_ko[ko]])

    with open(f"{prefix}_kos.txt", "w") as file_out:
        file_out.write(",".join(sorted(proteins_per_ko)))


def parse_args():
    parser = argparse.ArgumentParser(
        description="Turn KOfam hmmsearch --domtblout output into KO assignments per protein and genome."
    )
    parser.add_argument(
        "--domtblout", required=True, help="hmmsearch --domtblout output"
    )
    parser.add_argument(
        "--ko-list", required=True, help="KOfam ko_list file, for KO descriptions"
    )
    parser.add_argument("--prefix", required=True, help="Prefix for the output files")
    return parser.parse_args()


if __name__ == "__main__":
    args = parse_args()
    main(args.domtblout, args.ko_list, args.prefix)
