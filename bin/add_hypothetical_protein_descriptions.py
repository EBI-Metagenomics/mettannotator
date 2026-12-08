#!/usr/bin/env python3

# Copyright 2024 EMBL - European Bioinformatics Institute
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
#

import argparse
import logging
import re
import sys
from enum import Enum
from typing import NamedTuple

from gff3_attributes import encode_value, format_attributes, parse_attributes

logging.basicConfig(level=logging.INFO)

EVALUE_CUTOFF = 1e-10
EGGNOG_DESCRIPTION_LENGTH_LIMIT = 12
EGGNOG_NOTE_LENGTH_LIMIT = 70
MINIMUM_IPR_MATCH = 0.10
# A family describes the whole protein, so a Family hit must cover most of it: a short match means
# the family name would be given to a protein it only partly describes.
MINIMUM_IPR_FAMILY_MATCH = 0.80

# Minimum percent identity for a UniRef cluster name to be transferred (both UniRef90 and UniRef50)
UNIREF_MIN_IDENTITY = 50.0
UNIREF90_SOURCE = "UniRef90"
UNIREF50_SOURCE = "UniRef50"
# Weak names (see WEAK_UNIREF_NAMES) are only used as a last resort. These labels are internal: they
# tell weak hits apart from informative ones, but the GFF reports both as UniRef90 or UniRef50.
UNIREF90_WEAK_SOURCE = "UniRef90(weak)"
UNIREF50_WEAK_SOURCE = "UniRef50(weak)"
REPORTED_SOURCE = {
    UNIREF90_WEAK_SOURCE: UNIREF90_SOURCE,
    UNIREF50_WEAK_SOURCE: UNIREF50_SOURCE,
}

# UniRef FASTA title: "UniRef90_A0A803U0R6 Ig-like domain-containing protein n=2 Tax=Anolis TaxID=28376 RepID=..."
UNIREF_TITLE_PATTERN = re.compile(
    r"^(?P<cluster>UniRef\d+_\S+)\s+(?P<name>.+?)\s+n=\d+\s+Tax="
)
# Building blocks for the weak, localisation-only names below
_QUALIFIER = (
    r"(?:(?:putative|probable|predicted|possible|conserved|uncharacteri[sz]ed) )?"
)
_LOCATION = (
    r"(?:exported|secreted|extracellular|membrane|integral membrane|inner membrane|"
    r"outer membrane|transmembrane|membrane-associated|membrane-anchored|cell surface|"
    r"surface|surface-anchored|cell wall|cell wall-anchored|cell envelope|periplasmic|"
    r"cytoplasmic|cytosolic)"
)
# Cluster names that carry no functional information and are never transferred.
# Matched against the whole name (case-insensitive).
UNINFORMATIVE_UNIREF_NAMES = [
    re.compile(pattern, re.IGNORECASE)
    for pattern in [
        # any uncharacterised or hypothetical protein, e.g. "Uncharacterized protein YhgN",
        # "Putative uncharacterized protein", "Conserved hypothetical protein"
        r"(?:putative |probable |predicted |conserved )?(?:uncharacteri[sz]ed|hypothetical)\b.*",
        r"(?:putative |conserved )?(?:protein|domain|family) of unknown function(?: \S+)?",
        r"(?:putative )?(?:predicted|unknown|unnamed) protein(?: product)?",
        # DUF names come from Pfam via InterPro; leave them to the InterPro priority levels
        r"(?:putative )?DUF\d+ (?:domain-containing |family )?protein(?: \S+)?",
        r"(?:putative |probable |predicted )?conserved protein",
        # E. coli / B. subtilis y-gene names, which by convention mark genes of unknown function
        r"(?:putative )?protein y[a-z]{2}[a-z0-9]*",
        # open reading frame and phage gene-product numbers, e.g. "ORF123", "Orf12 protein", "Gp45"
        r"(?:putative )?(?:orf|gp)[ -]?\d+[a-z]?(?: protein)?",
    ]
]
# Cluster names that only say where the protein is, e.g. "Exported protein", "Putative secreted protein",
# "Integral membrane protein", "Lipoprotein". UniRef is checked early in the priority order, so these
# names are kept out of the UniRef90/UniRef50 levels, where they would block a more specific InterPro
# or eggNOG product. They are used only if no other source gives a product, and are then reported
# as UniRef90 or UniRef50 like any other UniRef name. Names with anything else in them, such as
# "SusC/RagA family TonB-linked outer membrane protein", are transferred as normal.
# Matched against the whole name (case-insensitive).
WEAK_UNIREF_NAMES = [
    re.compile(pattern, re.IGNORECASE)
    for pattern in [
        rf"{_QUALIFIER}(?:{_LOCATION}[ -])?{_LOCATION} protein",
        rf"{_QUALIFIER}(?:{_LOCATION}[ -])?lipoprotein",
    ]
]


class UnirefHit(NamedTuple):
    name: str  # cluster name, transferred as the product
    cluster: str  # cluster accession, e.g. UniRef90_A0A803U0R6
    identity: str  # percent identity (DIAMOND pident)
    qcov: str  # percent of the query covered (DIAMOND qcovhsp)
    scov: str  # percent of the cluster representative covered (DIAMOND scovhsp)


def add_uniref_attributes(attributes_dict, hit: UnirefHit):
    """
    Record the UniRef hit a product was transferred from: the cluster goes into Dbxref as
    UniRef:<cluster> (to match Bakta's format) and the alignment statistics go into
    uniref_identity, uniref_qcov and uniref_scov, all placed after product_source.
    """
    hit_stats = {"uniref_identity": hit.identity, "uniref_qcov": hit.qcov, "uniref_scov": hit.scov}
    anchor = "product_source"
    for key, value in hit_stats.items():
        attributes_dict = insert_attribute_after(attributes_dict, anchor, key, value)
        anchor = key

    dbxref = f"UniRef:{hit.cluster}"
    if "Dbxref" in attributes_dict:
        existing = attributes_dict["Dbxref"].split(",")
        if (
            dbxref not in existing
        ):  # Bakta may already have cross-referenced this cluster
            attributes_dict["Dbxref"] = ",".join(existing + [dbxref])
    else:
        attributes_dict = insert_attribute_after(
            attributes_dict, "product_source", "Dbxref", dbxref
        )
    return attributes_dict


class GeneCaller(str, Enum):
    PROKKA = "prokka"
    BAKTA = "bakta"
    ENSEMBL = "ensembl"


def main(
    ipr_types_file,
    ipr_file,
    hierarchy_file,
    eggnog_file,
    infile,
    outfile,
    annotation_source: GeneCaller = GeneCaller.PROKKA,
    uniref90_file=None,
    uniref50_file=None,
):
    eggnog_info = load_eggnog(eggnog_file)
    uniref90_info, uniref90_weak_info = load_uniref_hits(uniref90_file)
    uniref50_info, uniref50_weak_info = load_uniref_hits(uniref50_file)
    uniref_info_by_source = {
        UNIREF90_SOURCE: uniref90_info,
        UNIREF50_SOURCE: uniref50_info,
        UNIREF90_WEAK_SOURCE: uniref90_weak_info,
        UNIREF50_WEAK_SOURCE: uniref50_weak_info,
    }
    if ipr_file:
        levels = load_hierarchy(hierarchy_file)
        ipr_types = load_ipr_types(ipr_types_file)
        ipr_info, ipr_memberdb_only = load_ipr(ipr_file, ipr_types, levels)
    else:
        ipr_info = dict()
        ipr_memberdb_only = dict()

    gene_caller = annotation_source
    fasta_flag = False
    with open(infile) as file_in, open(outfile, "w") as file_out:
        for line in file_in:
            if not fasta_flag:
                if line.startswith("##FASTA"):
                    fasta_flag = True
                    file_out.write(line)
                elif not line.startswith("#"):
                    (
                        contig,
                        tool,
                        feature,
                        start,
                        end,
                        blank1,
                        strand,
                        blank2,
                        col9,
                    ) = line.strip().split("\t")
                    if feature == "CDS":
                        attributes_dict = parse_attributes(col9)
                        if attributes_dict["product"] == "hypothetical protein":
                            found_function, function_source = get_function(
                                attributes_dict["ID"],
                                attributes_dict,
                                eggnog_info,
                                ipr_info,
                                ipr_memberdb_only,
                                gene_caller,
                                uniref90_info,
                                uniref50_info,
                                uniref90_weak_info,
                                uniref50_weak_info,
                            )

                            # UniFIRE names are already encoded by process_unifire_output.py;
                            # everything else is plain text that is cleaned up and then encoded
                            if not function_source == "UniFIRE":
                                found_function = clean_up_function(found_function)
                                if function_source == "eggNOG":
                                    (
                                        found_function,
                                        function_source,
                                        attributes_dict,
                                    ) = keep_or_move_to_note(
                                        found_function,
                                        function_source,
                                        attributes_dict,
                                        gene_caller,
                                    )
                                    # the eggNOG text went to Note, so fall back to a weak UniRef name
                                    if function_source == gene_caller.value:
                                        weak_function = get_weak_uniref_function(
                                            attributes_dict["ID"],
                                            uniref90_weak_info,
                                            uniref50_weak_info,
                                        )
                                        if weak_function:
                                            found_function, function_source = (
                                                weak_function
                                            )
                                            found_function = clean_up_function(
                                                found_function
                                            )
                                found_function = encode_value(found_function)
                            attributes_dict["product"] = found_function
                            # Bakta uses product name in two places - product and Name; update Name to match Bakta's
                            # format
                            if (
                                gene_caller == GeneCaller.BAKTA
                                and attributes_dict["Name"] == "hypothetical protein"
                            ):
                                attributes_dict["Name"] = found_function
                            # weak UniRef sources are internal labels; report them as plain UniRef
                            attributes_dict = insert_product_source(
                                attributes_dict,
                                REPORTED_SOURCE.get(function_source, function_source),
                            )
                            if function_source in uniref_info_by_source:
                                hit = uniref_info_by_source[function_source][
                                    attributes_dict["ID"]
                                ]
                                attributes_dict = add_uniref_attributes(
                                    attributes_dict, hit
                                )
                        else:
                            attributes_dict = insert_product_source(
                                attributes_dict, gene_caller.value
                            )
                        col9_updated = format_attributes(attributes_dict)
                        file_out.write(
                            "\t".join(
                                [
                                    contig,
                                    tool,
                                    feature,
                                    start,
                                    end,
                                    blank1,
                                    strand,
                                    blank2,
                                    col9_updated,
                                ]
                            )
                            + "\n"
                        )
                    else:
                        file_out.write(line)
                else:
                    file_out.write(line)
                    if "Bakta" in line:
                        gene_caller = GeneCaller.BAKTA
            else:
                file_out.write(line)


def keep_or_move_to_note(
    found_function, function_source, col9_dict, gene_caller: GeneCaller
):
    """
    Function aims to identify if a description is likely to be a sentence/paragraph rather than
    a succinct function description. If it's the former, move it to note and revert function to
    "hypothetical protein".
    """
    move_to_note = False
    description_length = len(found_function.split())
    if (
        description_length < EGGNOG_DESCRIPTION_LENGTH_LIMIT
    ):  # likely to be a proper description
        text_to_avoid = [
            " is ",
            "catalyzes",
            "catalyses",
            "functions as a",
            " also ",
            "plays ",
            "important",
            "could",
            "may ",
            " but ",
            "belongs to ",
            " to be ",
            " does ",
            "probably ",
            "possibly",
            "might ",
            "in addition to",
            "evidence by homology",
            " that ",
            "cleaves ",
            "most likely",
            "fasta scores",
            "typically",
            "Curated by",
            "identical to residues",
            "shows ",
            "seems ",
        ]
        starts_to_avoid = [
            "mediates ",
            "converts ",
            "reduces ",
            "located ",
            "controls ",
            "due to ",
            "during ",
            "contacts ",
            "conducts ",
            "binds ",
            "destroys ",
            "displays ",
            "transfers ",
            "effects ",
            "affects ",
            "this ",
            "makes ",
            "introduces ",
            "involved ",
            "hydrolyzes ",
            "hydrolyses ",
            "initiates ",
            "required for ",
            "required during ",
            "recognizes ",
            "recognises ",
            "has ",
            "is ",
            "it ",
            "its ",
            "functions ",
            "enhances ",
            "confers ",
            "acts ",
            "responsible for ",
            "similarity to ",
            "evidence ",
            "represses ",
            "related to",
            "best ",
            "can ",
            "enables ",
            "encoded ",
            "encodes ",
            "excises ",
            "exhibits ",
            "facilitates ",
            "found ",
            "forms ",
            "including ",
            "in ",
            "modulates ",
            "participates ",
            "there are ",
            "the result ",
            "thought ",
            "to ",
            "when ",
            "which ",
            "protein conserved in ",
            "uncharacterized protein conserved in ",
            "uncharacterised protein conserved in ",
            "Uncharacterised protein family",
            "Uncharacterized protein family",
            "short repeat of unknown function",
            "hmm ",
            "protein of uncharacterised function",
            "once ",
            "now ",
            "not ",
            "by ",
            "as ",
            "works ",
            "upon ",
            "specifically",
            "Some similarities",
            "provides ",
            "promotes ",
            "possible ",
            "necessary for ",
            "Identified ",
            "contains ",
            "causes ",
            "Best Blast",
            "believed",
            "because",
            "Although",
            "Also ",
            "allows ",
            "Aids ",
            "After ",
            "Adds ",
        ]
        full_desc_to_avoid = [
            "PFAM conserved",
            "Conserved hypothetical protein",
            "conserved protein",
            "Uncharacterised conserved protein",
            "conserved domain",
            "protein of unknown function",
            "family of unknown function",
            "domain of unknown function",
        ]
        if any(phrase.lower() in found_function.lower() for phrase in text_to_avoid):
            move_to_note = True
        if (
            any(
                found_function.lower().startswith(phrase.lower())
                for phrase in starts_to_avoid
            )
            and not found_function == "ThiS family protein"
        ):
            move_to_note = True
        if any(
            found_function.lower() == phrase.lower() for phrase in full_desc_to_avoid
        ):
            move_to_note = True
        # if  length is 1 word and looks like this: tigr02436, move to note
        if len(found_function.split(" ")) == 1 and found_function.lower().startswith(
            "tigr"
        ):
            move_to_note = True
        # Move records that are InterPro IDs with no/little other information to note
        if (
            len(found_function.split(" ")) < 5
            and "InterPro" in found_function
            and "IPR" in found_function
        ):
            move_to_note = True
        if move_to_note:
            col9_dict = move_function_to_note(found_function, col9_dict)
            found_function = "hypothetical protein"
            function_source = gene_caller.value
    else:
        # Product is too long, move to note
        col9_dict = move_function_to_note(found_function, col9_dict)
        found_function = "hypothetical protein"
        function_source = gene_caller.value
    return found_function, function_source, col9_dict


def move_function_to_note(found_function, col9_dict):
    # Encode the text, but not the ", " that joins it to an existing Note: in GFF3 an unencoded
    # comma separates multiple values of an attribute.
    found_function = encode_value(found_function)
    if "Note" in col9_dict.keys():
        col9_dict["Note"] = col9_dict["Note"] + ", eggNOG:" + found_function
        return col9_dict
    else:
        # insert note after locus tag
        keys_list = list(col9_dict.keys())
        locus_tag_index = keys_list.index("locus_tag")
        return (
            {k: col9_dict[k] for k in keys_list[: locus_tag_index + 1]}
            | {"Note": "eggNOG:" + found_function}
            | {k: col9_dict[k] for k in keys_list[locus_tag_index + 1 :]}
        )


def clean_up_function(found_function):
    found_function_lower = found_function.lower()
    if "domain" in found_function_lower:
        found_function = reformat_domain(found_function)
    if (
        found_function_lower.endswith("family")
        and "protein" not in found_function.lower()
    ):
        found_function += " protein"
    if (
        found_function_lower.endswith("binding")
        and "protein" not in found_function_lower
        and "domain" not in found_function_lower
    ):
        found_function += " protein"
    return found_function


def count_initial_dashes(s):
    return len(s) - len(s.lstrip("-"))


def load_hierarchy(parent_child_file):
    counter = dict()
    levels = dict()
    with open(parent_child_file) as file_in:
        for line in file_in:
            depth = count_initial_dashes(line)
            term = line.lstrip("-").strip().split("::")[0]
            if term in levels:
                if depth > levels[term]:
                    levels[term] = depth
            else:
                levels[term] = depth
            counter[term] = counter.get(term, 0) + 1
    return levels


def insert_product_source(my_dict, source):
    return insert_attribute_after(my_dict, "product", "product_source", source)


def insert_attribute_after(my_dict, anchor_key, new_key, value):
    keys_list = list(my_dict.keys())
    anchor_index = keys_list.index(anchor_key)
    return (
        {k: my_dict[k] for k in keys_list[: anchor_index + 1]}
        | {new_key: value}
        | {k: my_dict[k] for k in keys_list[anchor_index + 1 :]}
    )


def get_function(
    acc,
    attributes_dict,
    eggnog_annot,
    ipr_info,
    ipr_memberdb_only,
    gene_caller: GeneCaller,
    uniref90_info=None,
    uniref50_info=None,
    uniref90_weak_info=None,
    uniref50_weak_info=None,
):
    """
    Identify function by carrying it over from a db match. The following priority is used:
    Priority 1: UniFIRE protein recommended full name (the first one if there are several, they are already sorted so that UniRule is first)
    Priority 2: InterPro Family (NCBIfam)
    Priority 3: InterPro Family (except NCBI fam; Pfam prioritised)
    Priority 4: UniRef90 cluster name (>= 50% identity, >= 80% query and subject coverage)
    Priority 5: InterPro Domain (NCBIfam)
    Priority 6: InterPro Domain (except NCBIfam; Pfam prioritised)
    Priority 7: InterPro member db (NCBIfam)
    Priority 8: InterPro member db (except SUPERFAMILY, Gene3D, NCBIfam; Pfam prioritised)
    Priority 9: UniRef50 cluster name (>= 50% identity, >= 80% query and subject coverage)
    Priority 10: InterPro (SUPERFAMILY or Gene3D)
    Priority 11: InterPro member db (SUPERFAMILY and Gene3D)
    Priority 12: eggNOG
    Priority 13: UniRef90 weak (localisation-only) cluster name, e.g. "Lipoprotein"
    Priority 14: UniRef50 weak (localisation-only) cluster name

    A full-length UniRef90 match describes the whole protein, so it ranks above domain-level
    InterPro matches; curated family assignments (UniFIRE, InterPro Family) still win. UniRef50
    clusters are broader, so the broad function usually transfers but specifics may not; UniRef50
    therefore ranks below the signature-based InterPro matches and above superfamilies and eggNOG.
    Names that only give a location (WEAK_UNIREF_NAMES) would block more specific products if
    used at priorities 4 and 9, so they are only used when nothing else is available. Priorities
    13 and 14 return the internal sources UniRef90(weak) and UniRef50(weak); main() writes them to
    the GFF as UniRef90 and UniRef50 (see REPORTED_SOURCE).

    :param acc: query protein accession
    :param attributes_dict: column 9 from GFF with annotation for query protein
    :param eggnog_annot: saved eggNOG annotations
    :param ipr_info: InterPro annotation
    :param ipr_memberdb_only: annotations that don't have IPR accessions but are from InterPro member databases
    :param uniref90_info: best informative UniRef90 hit per protein, {acc: UnirefHit}
    :param uniref50_info: best informative UniRef50 hit per protein, {acc: UnirefHit}
    :param uniref90_weak_info: best weak UniRef90 hit per protein, {acc: UnirefHit}
    :param uniref50_weak_info: best weak UniRef50 hit per protein, {acc: UnirefHit}
    :return: function, source db
    """
    uniref90_info = uniref90_info or dict()
    uniref50_info = uniref50_info or dict()

    if "uf_prot_rec_fullname" in attributes_dict:
        # UniFIRE results can contain several protein names, separated by unencoded commas and listed with UniRule
        # first (see process_unifire_output.py); a protein gets one product, giving priority to the first
        return attributes_dict["uf_prot_rec_fullname"].split(",")[0], "UniFIRE"
    if acc in ipr_info and "Family" in ipr_info[acc]:
        func_description, source = get_description_and_source(ipr_info[acc], "Family")
        if func_description:
            return func_description, source
    if acc in uniref90_info:
        return uniref90_info[acc].name, UNIREF90_SOURCE
    if acc in ipr_info and "Domain" in ipr_info[acc]:
        func_description, source = get_description_and_source(ipr_info[acc], "Domain")
        if func_description:
            return func_description, source
    if acc in ipr_memberdb_only:
        func_description, source = get_description_and_source(
            ipr_memberdb_only[acc], "no_type"
        )
        if func_description:
            return func_description, source

    if acc in uniref50_info:
        return uniref50_info[acc].name, UNIREF50_SOURCE

    if acc in ipr_info and "Homologous_superfamily" in ipr_info[acc]:
        func_description, source = get_superfamily_info(
            ipr_info[acc]["Homologous_superfamily"]
        )
        if func_description:
            return func_description, source

    if acc in ipr_memberdb_only and any(
        db in {"SUPERFAMILY", "Gene3D"}
        for db in ipr_memberdb_only[acc]["no_type"].keys()
    ):
        selected_keys = ["SUPERFAMILY", "Gene3D"]
        subset_dict = dict()
        for key in selected_keys:
            if key in ipr_memberdb_only[acc]["no_type"]:
                subset_dict[key] = ipr_memberdb_only[acc]["no_type"][key]
        func_description, source = get_superfamily_info(subset_dict)

        if func_description:
            return func_description, source

    if acc in eggnog_annot:
        return eggnog_annot[acc], "eggNOG"

    weak_function = get_weak_uniref_function(
        acc, uniref90_weak_info, uniref50_weak_info
    )
    if weak_function:
        return weak_function

    return "hypothetical protein", gene_caller.value


def get_weak_uniref_function(acc, uniref90_weak_info=None, uniref50_weak_info=None):
    """
    Last-resort product from a weak (localisation-only) UniRef cluster name, UniRef90 first.

    :return: (function, source db), or None if neither database has a weak hit for the protein
    """
    for weak_info, source in (
        (uniref90_weak_info, UNIREF90_WEAK_SOURCE),
        (uniref50_weak_info, UNIREF50_WEAK_SOURCE),
    ):
        if weak_info and acc in weak_info:
            return weak_info[acc].name, source
    return None


def get_description_and_source(my_dict, ipr_type):
    if "NCBIfam" in my_dict[ipr_type]:
        func_description, source = pull_out_description(
            my_dict[ipr_type]["NCBIfam"], "sig_desc", "ipr_desc"
        )
        source_description = format_source("NCBIfam", source)
        return func_description, source_description
    elif any(key.lower() not in {"superfamily", "gene3d"} for key in my_dict[ipr_type]):
        highest_match = get_best_match(my_dict[ipr_type])
        db = next(iter(highest_match))
        func_description, source = pull_out_description(
            highest_match[db], "ipr_desc", "sig_desc"
        )
        source_description = format_source(db, source)
        return func_description, source_description
    else:
        return "", ""


def get_superfamily_info(my_dict):
    if len(my_dict.keys()) == 1:
        db = next(iter(my_dict.keys()))
        description, source = pull_out_description(my_dict[db], "ipr_desc", "sig_desc")
        source_description = format_source(db, source)
    else:
        db = find_higher_match(my_dict)
        description, source = pull_out_description(my_dict[db], "ipr_desc", "sig_desc")
        source_description = format_source(db, source)
    return description, source_description


def format_source(db, source):
    if source == "ipr_desc":
        return f"InterPro({db})"
    else:
        return db


def get_best_match(ipr_dict):
    best_fraction = 0
    best_level = 0
    highest_match = dict()
    for db in ipr_dict:
        if db.lower() not in ["superfamily", "gene3d"] and (
            ipr_dict[db]["sig_desc"] != "-" or ipr_dict[db]["ipr_desc"] != "-"
        ):
            if ipr_dict[db]["level"] > best_level or (
                ipr_dict[db]["level"] == best_level
                and ipr_dict[db]["match"] > best_fraction
            ):
                best_fraction = ipr_dict[db]["match"]
                best_level = ipr_dict[db]["level"]
                highest_match = dict()
                highest_match[db] = ipr_dict[db]
    if (
        "Pfam" not in highest_match and best_fraction > 0.20
    ):  # there is room to reduce best match
        if (
            "Pfam" in ipr_dict
            and best_fraction - ipr_dict["Pfam"]["match"] < 0.10
            and ipr_dict["Pfam"]["level"] >= best_level
        ):
            return {"Pfam": ipr_dict["Pfam"]}
    return highest_match


def find_higher_match(my_dict):
    keys = list(my_dict.keys())
    if len(keys) != 2:
        raise ValueError("The superfamily dictionary should have exactly 2 keys.")

    key1, key2 = keys
    match1 = my_dict[key1]["match"]
    match2 = my_dict[key2]["match"]

    if match1 > match2:
        return key1
    elif match2 > match1:
        return key2
    else:
        return "Gene3D"  # Return Gene3d if match values are equal


def pull_out_description(my_dict, first_priority, second_priority):
    if not my_dict[first_priority] == "-":
        return my_dict[first_priority], first_priority
    else:
        return my_dict[second_priority], second_priority


def load_uniref_hits(file, min_identity=UNIREF_MIN_IDENTITY):
    """
    Load the DIAMOND output of the search against a UniRef database and keep, for each protein,
    the highest-scoring hit with an informative cluster name and, separately, the highest-scoring
    hit with a weak (localisation-only) cluster name. Uninformative names are dropped.

    Columns, as written by the DIAMOND_BLASTP module (--outfmt 6 with --header simple):
    qseqid stitle qlen slen length qcovhsp pident evalue bitscore scovhsp

    :param file: path to the DIAMOND TSV; None or an empty file give no hits
    :param min_identity: minimum percent identity for a cluster name to be transferred
    :return: ({protein accession: UnirefHit} for informative names,
              {protein accession: UnirefHit} for weak names)
    """
    best_hits = {"informative": dict(), "weak": dict()}
    if not file:
        return best_hits["informative"], best_hits["weak"]
    with open(file) as file_in:
        for line in file_in:
            if line.startswith("qseqid"):  # header written by --header simple
                continue
            cols = line.rstrip("\n").split("\t")
            acc, stitle, _, _, _, qcov, identity, evalue, bitscore, scov = cols
            if float(identity) < min_identity or float(evalue) > EVALUE_CUTOFF:
                continue
            cluster, name = parse_uniref_title(stitle)
            name_class = classify_uniref_name(name)
            if name_class == "uninformative":
                continue
            hits = best_hits[name_class]
            # Ties keep the first hit, which is DIAMOND's own ranking
            if acc not in hits or float(bitscore) > hits[acc][0]:
                hits[acc] = (
                    float(bitscore),
                    UnirefHit(name, cluster, identity, qcov, scov),
                )
    return tuple(
        {acc: hit for acc, (_, hit) in best_hits[name_class].items()}
        for name_class in ("informative", "weak")
    )


def parse_uniref_title(stitle):
    """
    Split a UniRef FASTA title into the cluster accession and the cluster name.
    Returns None if the title is not in the UniRef format.
    """
    match = UNIREF_TITLE_PATTERN.match(stitle)
    if not match:
        return None
    name = re.sub(r"\s*\(Fragment\)$", "", match.group("name")).strip()
    return match.group("cluster"), name


def classify_uniref_name(name):
    """
    :return: "uninformative" (never transferred), "weak" (localisation only, used as a last
             resort) or "informative" (transferred at the UniRef90/UniRef50 priority levels)
    """
    if not name or any(
        pattern.fullmatch(name) for pattern in UNINFORMATIVE_UNIREF_NAMES
    ):
        return "uninformative"
    if any(pattern.fullmatch(name) for pattern in WEAK_UNIREF_NAMES):
        return "weak"
    return "informative"


def is_informative_uniref_name(name):
    return classify_uniref_name(name) == "informative"


def load_eggnog(file):
    eggnog_info = dict()
    with open(file) as file_in:
        for line in file_in:
            if not line.startswith("#"):
                cols = line.strip().split("\t")
                try:
                    evalue = float(cols[2])
                except:  # noqa: E722
                    continue
                if evalue > EVALUE_CUTOFF:
                    continue
                exclude_eggnog_partial = [
                    "proteins of unknown function",
                    "non supervised orthologous group",
                    "psort location",
                    "may contain a frame shift",
                    "annotation was generated",
                    "no Hp match",
                    "No similarity found",
                    "No significant database",
                    "No significant BLAST",
                    "open reading frame",
                    "Blast hits to",
                ]
                exclude_eggnog_full = [
                    "-",
                    "domain, protein",
                    "domain protein",
                    "domain, family member",
                    "domain) protein",
                    "domain) containing",
                    "domain only",
                    "protein domain containing",
                    "Encoded by",
                    "Family of unknown function",
                    "Domain of unknown function",
                    "Protein of unknown function",
                    "Uncharacterised protein family",
                    "Uncharacterized protein family",
                    "by glimmer",
                    "by glimmer2",
                    "by glimmer3",
                    "by sequence",
                    "by modhmm",
                    "by jigsaw",
                    "by TMHMM2.0 at aa",
                    "by MetaGeneAnnotator",
                    "by GeneMark",
                    "component",
                    "Family of",
                    "Family membership",
                    "family member",
                    "superfamily protein",
                    "superfamily. Protein",
                    "superfamily",
                    "superfamily, member",
                    "I and II",
                    "implicated in the recycling of the",
                    "manually curated",
                    "multi-drug",
                    "protein involved in",
                    "Alternative locus ID",
                    "amino acid",
                    "Weak similarity to UniProt",
                    "overlaps another CDS with the same product name",
                    "No homology to any previously reported sequences",
                    "There are 9 addittional ORFs identical to this one",
                    "Product inferred by homology to UniProt",
                    "protein domain associated with",
                    "acid) synthase",
                    "unnamed protein",
                    "this gene contains a nucleotide ambiguity which may be the result of a sequencing error",
                    "source UniProtKB",
                    "some similarities with uniprot",
                    "silverDB",
                    "sequence",
                    "protein).. Source PGD",
                    "protein). Source PGD",
                    "protein)-related protein",
                    "protein)-like",
                    "protein with multiple",
                    "previously reported",
                    "multiple",
                    "molecule",
                    "function. Source PGD",
                    "function",
                    "essential",
                    "electron",
                    "containing protein",
                    "chromosome",
                    "Highly divergent",
                    "Belongs to the",
                    "as a",
                    "6) homolog",
                    "Source PGD",
                    "protein.. Source PGD",
                    "gene. Source PGD",
                    "family protein. Source PGD",
                    "a. Source PGD",
                    "-domain-containing protein",
                    "Corresponds to locus_tag",
                    "Function proposed based on presence of conserved amino acid motif, structural feature or limited homology",
                    "Conserved gene of",
                    "IMG reference gene",
                    "An automated process has identified a potential problem with this gene model",
                    "aa) fasta scores E()",
                ]
                exclude_eggnog_start = [
                    "of ",
                    "but ",
                    "But ",
                    "however",
                    "However",
                    "to ",
                    "with ",
                    "which ",
                    "thus ",
                    "then ",
                    "that ",
                    "or ",
                    "more specifically ",
                    "due ",
                    "deleted ",
                    "bases in ",
                    "are ",
                    "and ",
                    "And ",
                    "and, ",
                    "across ",
                    "aa, and",
                    "aa)",
                    "aa and ",
                    "Best DB hits BLAST",
                ]
                exclude_eggnog_end = [
                    " and",
                    " which",
                    " with",
                    " to",
                    " of",
                    " is",
                    " the",
                    " for",
                    " in",
                    " or",
                    " a",
                ]
                patterns = [
                    r"^[0-9]+[.)]* Source PGD$",  # e.g., "2). Source PGD"
                    r"^[0-9]+ homolog$",  # e.g., "2 homolog"
                    r"^[0-9]+ like [0-9]+$",  # e.g., "2 like 1"
                    r"^multiple [0-9]+$",  # e.g., "multiple 2"
                    r"^molecule [0-9]+$",  # e.g., "molecule 2"
                ]
                if (
                    all(
                        phrase.lower() not in cols[7].lower()
                        for phrase in exclude_eggnog_partial
                    )
                    and all(
                        phrase.lower() != cols[7].lower()
                        for phrase in exclude_eggnog_full
                    )
                    and not any(
                        cols[7].startswith(phrase) for phrase in exclude_eggnog_start
                    )
                    and not any(
                        cols[7].endswith(phrase) for phrase in exclude_eggnog_end
                    )
                    and not any(re.match(p, cols[7]) for p in patterns)
                    and not len(cols[7].split(" ")) > EGGNOG_NOTE_LENGTH_LIMIT
                ):
                    function = cols[7]
                    # trim function from the left if it doesn't start with a letter or a digit
                    function = clean_up_eggnog_function(function)
                    for i, char in enumerate(function):
                        if char.isalnum():
                            function = function[i:]
                            break
                    eggnog_info[cols[0]] = function
    return eggnog_info


def clean_up_eggnog_function(func_description):
    # remove initial non-alphanumeric characters except an opening bracket
    if not func_description.startswith("(") and not func_description[0].isalnum():
        for i, char in enumerate(func_description):
            if char.isalnum() or char == "(":
                func_description = func_description[i:]
                break
    if (
        func_description.lower().startswith("belongs to the")
        and len(func_description.split()) < EGGNOG_DESCRIPTION_LENGTH_LIMIT
    ):
        words = func_description.split()
        func_description = " ".join(words[3:])
    func_description = func_description.replace("'phage'", "phage").replace(
        '"phage"', "phage"
    )
    if func_description.endswith("ase activity") and len(func_description.split()) < 5:
        func_description = func_description.replace("ase activity", "ase-like protein")
    if "kinase" in func_description.lower():
        # replace multiple occurrences of the word kinase
        func_description = re.sub(
            r"\b(kinase)(\s+\1)+\b", "kinase", func_description, flags=re.IGNORECASE
        )
    if func_description.startswith("activity. It is involved in the biological"):
        func_description = re.sub(
            "activity. It is involved in the biological",
            "involved in the biological",
            func_description,
        )
    if func_description.lower() == "membrane":
        func_description = "membrane protein"
    if len(func_description.split(" ")) == 1 and "DUF" in func_description:
        func_description = func_description.replace("(", "").replace(")", "")
        if func_description.startswith("DUF"):
            func_description = func_description + " domain-containing protein"
    if all(
        text in func_description.lower()
        for text in ["duf", "domain of unknown function"]
    ) or re.match(r"^Pfam:DUF\d+$", func_description):
        func_description = cleanup_duf(func_description)
    return func_description


def load_ipr_types(ipr_types_file):
    ipr_types = dict()
    with open(ipr_types_file) as file_in:
        for line in file_in:
            if line.startswith("IPR"):
                acc, type, _ = line.strip().split("\t")
                ipr_types[acc] = type
    return ipr_types


def load_ipr(file, ipr_types, ipr_levels):
    ipr_info = dict()  # hit is assigned an interpro id
    ipr_memberdb_only = dict()  # hit only exists in a member database

    with open(file) as file_in:
        for line in file_in:
            cols = line.strip().split("\t")
            (
                acc,
                seq_len,
                db,
                sig_description,
                start,
                end,
                evalue,
                ipr_acc,
                ipr_description,
            ) = (
                cols[0],
                cols[2],
                cols[3],
                cols[5],
                cols[6],
                cols[7],
                cols[8],
                cols[11],
                cols[12],
            )
            if evalue == "-":
                evalue = 1
            else:
                evalue = float(evalue)
            if evalue > EVALUE_CUTOFF:
                continue
            if db in ["ProSiteProfiles", "Coils", "MobiDBLite", "PRINTS"]:
                continue
            if (
                sig_description.lower() == "uncharacterized"
                or sig_description.lower() == "uncharacterised"
            ):
                sig_description = "-"
            if (
                ipr_description.lower() == "uncharacterized"
                or ipr_description.lower() == "uncharacterised"
            ):
                ipr_description = "-"
            if db == "PANTHER":
                sig_description = clean_panther(sig_description)
            if all(
                text in sig_description.lower()
                for text in ["duf", "domain of unknown function"]
            ):
                sig_description = cleanup_duf(sig_description)
            if all(
                text in ipr_description.lower()
                for text in ["duf", "domain of unknown function"]
            ):
                ipr_description = cleanup_duf(ipr_description)
            if sig_description == "-" and ipr_description == "-":
                continue
            perc_match = (int(end) - int(start) + 1) / int(seq_len)
            if perc_match < MINIMUM_IPR_MATCH:
                continue
            if not ipr_acc == "-":
                if ipr_acc not in ipr_levels:
                    level = 0
                else:
                    level = ipr_levels[ipr_acc]
            if not ipr_acc == "-":
                try:
                    ipr_type = ipr_types[ipr_acc]
                except ValueError:
                    continue  # entry is no longer in InterPro
                if ipr_type not in ["Domain", "Family", "Homologous_superfamily"]:
                    continue
                if ipr_type == "Family" and perc_match < MINIMUM_IPR_FAMILY_MATCH:
                    continue
                ipr_info = save_to_dict(
                    ipr_info,
                    acc,
                    db,
                    perc_match,
                    ipr_description,
                    sig_description,
                    ipr_type,
                    level,
                )
            else:
                ipr_memberdb_only = save_to_dict(
                    ipr_memberdb_only,
                    acc,
                    db,
                    perc_match,
                    ipr_description,
                    sig_description,
                    "no_type",
                    0,  # no InterPro accession, so no level in the hierarchy
                )
    return ipr_info, ipr_memberdb_only


def save_to_dict(
    res_dict, acc, db, perc_match, ipr_description, sig_description, ipr_type, level
):
    entry = res_dict.setdefault(acc, {}).setdefault(ipr_type, {}).setdefault(db, {})

    if "level" in entry and isinstance(entry["level"], int):
        # For Family and Domain entries, prioritise replacement with a lower level term rather than a better percent
        # match. Lower level has a higher numerical value (level 2 is lower than 0). Only replace with a better
        # percent match if the level is not lower.
        if (ipr_type in ["Family", "Domain"] and level > entry["level"]) or (
            perc_match > entry["match"] and level == entry["level"]
        ):
            entry.update(
                {
                    "match": perc_match,
                    "ipr_desc": ipr_description,
                    "sig_desc": sig_description,
                    "level": level,
                }
            )
    else:
        entry.update(
            {
                "match": perc_match,
                "ipr_desc": ipr_description,
                "sig_desc": sig_description,
                "level": level,
            }
        )

    return res_dict


def reformat_domain(string):
    substrings_to_exclude = [
        "domain-containing",
        "domain contain",
        "domain protein",
        "domain-related",
        "domain related",
        "domain superfamily",
        "domain family",
        "domain-",
        "protein",
    ]
    if all(substring not in string.lower() for substring in substrings_to_exclude):
        return string.replace("domain", "domain-containing protein")
    else:
        return string


def cleanup_duf(description):
    duf = None
    # Check if description contains only 5 words and contains DUF followed by digits
    if len(description.split()) == 5:
        match = re.search(r"\bDUF\d+\b", description)
        if match:
            duf = match.group()

    # Check if description matches "Pfam:DUF<digits>"
    elif re.match(r"^Pfam:DUF\d+$", description):
        duf = description.split(":")[1]

    if duf:
        description = duf + " domain-containing protein"
    return description


def clean_panther(sig_description):
    starts_to_exclude = ["meiotically up-regulated gene", "domain protein"]
    full_strings_to_exclude = [
        "family protein, putative-related",
        "putative-related",
        "protein, putative-related",
        "conserved protein",
        "domain-containing protein, putative-related",
        "unnamed product",
        "unnamed product-related",
        "expressed protein",
        "orf",
    ]
    partial_strings_to_exclude = ["whole genome shotgun sequence"]
    for start in starts_to_exclude:
        if sig_description.lower().startswith(start):
            return "-"
    for full_string in full_strings_to_exclude:
        if sig_description.lower() == full_string:
            return "-"
    for partial_string in partial_strings_to_exclude:
        if partial_string in sig_description.lower():
            return "-"
    return sig_description


def parse_args():
    parser = argparse.ArgumentParser(
        description=(
            "The script Uses UniFIRE information, InterProScan, UniRef and eggNOG outputs to, where possible, change "
            "product description from 'hypothetical protein' to a putative function based on homology to db entrees."
        )
    )
    parser.add_argument(
        "--ipr-output",
        required=False,
        help="The path to the TSV file produced by InterProScan.",
    )
    parser.add_argument(
        "--ipr-entries",
        required=False,
        help="The path to the entries.list file from InterPro. Required if --ipr-output is provided.",
    )
    parser.add_argument(
        "--ipr-hierarchy",
        required=False,
        help="The path to the ParentChildTreeFile.txt file from InterPro. Required if --ipr-output is provided.",
    )
    parser.add_argument(
        "--eggnog-output",
        required=True,
        help="The path to the TSV annotations file produced by emapper.",
    )
    parser.add_argument(
        "--uniref90",
        required=False,
        help=(
            "The path to the DIAMOND TSV from the search against UniRef90 "
            "(columns: qseqid stitle qlen slen length qcovhsp pident evalue bitscore scovhsp)."
        ),
    )
    parser.add_argument(
        "--uniref50",
        required=False,
        help=(
            "The path to the DIAMOND TSV from the search against UniRef50 "
            "(columns: qseqid stitle qlen slen length qcovhsp pident evalue bitscore scovhsp)."
        ),
    )
    parser.add_argument(
        "-i",
        dest="infile",
        required=True,
        help="The path to the input GFF with all annotations in place, including UniFIRE.",
    )
    parser.add_argument(
        "-o",
        dest="outfile",
        required=True,
        help="Path to the output file where the result will be saved.",
    )
    parser.add_argument(
        "--annotation-source",
        dest="annotation_source",
        type=GeneCaller,
        choices=GeneCaller,
        default=GeneCaller.PROKKA,
        help="Gene calling source (default: prokka). Controls the product_source label.",
    )
    return parser.parse_args()


if __name__ == "__main__":
    args = parse_args()
    if args.ipr_output:
        if not args.ipr_entries or not args.ipr_hierarchy:
            sys.exit(
                "If parsing of InterProScan output is required, both --ipr-hierarchy and --ipr-entries must be "
                "provided."
            )
    else:
        logging.info("InterProScan output is not provided, will proceed without.")
    main(
        args.ipr_entries,
        args.ipr_output,
        args.ipr_hierarchy,
        args.eggnog_output,
        args.infile,
        args.outfile,
        args.annotation_source,
        args.uniref90,
        args.uniref50,
    )
