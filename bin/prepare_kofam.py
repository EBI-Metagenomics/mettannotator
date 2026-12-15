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
Build kofam_modified.hmm from the KOfam release on GenomeNet (profiles.tar.gz and ko_list.gz),
the same way as --generate_kofam_db in EBI-Metagenomics/reference-databases-preprocessing-pipeline
(bin/add_metadata_to_hmm.py), so hmmsearch --cut_ga applies each KO's own score threshold.

Each profile with a 'domain' or 'full' threshold in ko_list gets:
    DESC  <KO definition>                  before LENG
    GA    <threshold> <threshold>          before STATS, for 'domain' thresholds
    GA    <threshold> 25.0                 before STATS, for 'full' thresholds
Profiles without a threshold are left out. An uncompressed ko_list is written alongside.
"""

import argparse
import csv
import gzip
import io
import shutil
import tarfile
from pathlib import Path

FULL_SCORE_DOMAIN_GA = "25.0"


def load_ko_list(ko_list):
    """{KO: (DESC line, GA line)} for the KOs with a 'domain' or 'full' threshold."""
    with gzip.open(ko_list, "rt") as file_in:
        ko_lines = {}
        for row in csv.DictReader(file_in, delimiter="\t"):
            threshold = row["threshold"]
            if row["score_type"] == "domain":
                ga = f"GA    {threshold} {threshold}\n"
            elif row["score_type"] == "full":
                ga = f"GA    {threshold} {FULL_SCORE_DOMAIN_GA}\n"
            else:
                continue
            ko_lines[row["knum"]] = (f"DESC  {row['definition']}\n", ga)
        return ko_lines


def add_desc_and_ga(profile_lines, desc_line, ga_line):
    """The profile with DESC inserted before LENG and GA before STATS."""
    modified = []
    for line in profile_lines:
        if line.startswith("LENG"):
            modified.append(desc_line)
        elif line.startswith("STATS") and ga_line:
            modified.append(ga_line)
            ga_line = None
        modified.append(line)
    return modified


def main(profiles, ko_list, outdir):
    ko_lines = load_ko_list(ko_list)
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    with tarfile.open(profiles, "r:gz") as tar, open(
        outdir / "kofam_modified.hmm", "w"
    ) as hmm_out:
        for member in tar:
            if not member.isfile() or not member.name.endswith(".hmm"):
                continue
            profile_lines = io.TextIOWrapper(tar.extractfile(member)).readlines()
            ko = next(
                line for line in profile_lines if line.startswith("NAME")
            ).split()[1]
            if ko in ko_lines:
                hmm_out.writelines(add_desc_and_ga(profile_lines, *ko_lines[ko]))

    with gzip.open(ko_list, "rb") as file_in, open(
        outdir / "ko_list", "wb"
    ) as file_out:
        shutil.copyfileobj(file_in, file_out)


def parse_args():
    parser = argparse.ArgumentParser(
        description="Build kofam_modified.hmm, with KO thresholds as GA cut-offs, from a KOfam release."
    )
    parser.add_argument("--profiles", required=True, help="KOfam profiles.tar.gz")
    parser.add_argument("--ko-list", required=True, help="KOfam ko_list.gz")
    parser.add_argument(
        "--outdir", required=True, help="Folder for kofam_modified.hmm and ko_list"
    )
    return parser.parse_args()


if __name__ == "__main__":
    args = parse_args()
    main(args.profiles, args.ko_list, args.outdir)
