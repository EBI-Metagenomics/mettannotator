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

from bin.prepare_gff_for_conversion import (
    collect_go_terms,
    modify_line,
    move_uniref_dbxref_to_note,
)

def cds_line(col9):
    return "\t".join(["contig_1", "Prokka", "CDS", "1", "300", ".", "+", "0", col9])


def test_move_uniref_dbxref_to_note_only_uniref():
    attributes = {"ID": "p1", "Dbxref": "UniRef:UniRef90_AAA", "product": "X"}
    assert move_uniref_dbxref_to_note(attributes) == {
        "ID": "p1",
        "product": "X",
        "Note": "UniRef_cluster:UniRef90_AAA",
    }


def test_move_uniref_dbxref_to_note_keeps_other_dbxrefs_and_note():
    attributes = {
        "ID": "p1",
        "Dbxref": "SO:0001217,UniRef:UniRef100_A,UniRef:UniRef90_B",
        "Note": "existing note",
    }
    assert move_uniref_dbxref_to_note(attributes) == {
        "ID": "p1",
        "Dbxref": "SO:0001217",
        "Note": "existing note,UniRef_cluster:UniRef100_A,UniRef_cluster:UniRef90_B",
    }


def test_move_uniref_dbxref_to_note_no_uniref():
    attributes = {"ID": "p1", "Dbxref": "COG:COG0563"}
    assert move_uniref_dbxref_to_note(dict(attributes)) == attributes
    assert move_uniref_dbxref_to_note({"ID": "p1"}) == {"ID": "p1"}


def test_modify_line_uniref_product():
    line = cds_line(
        "ID=p1;locus_tag=p1;product=Ferredoxin;product_source=UniRef50;"
        "Dbxref=UniRef:UniRef50_BBB;uniref_identity=61.5;uniref_qcov=88;uniref_scov=90.3;"
        "pfam=PF00037"
    )
    col9 = modify_line(line).split("\t")[8]
    # UniRef is not an INSDC db_xref database, so the cluster and hit statistics go into Note
    assert col9 == (
        "ID=p1;locus_tag=p1;product=Ferredoxin;product_source=UniRef50;"
        "Note=UniRef_cluster:UniRef50_BBB,UniRef_identity:61.5,"
        "UniRef_query_coverage:88,UniRef_subject_coverage:90.3;"
        "Dbxref=PFAM:PF00037"
    )


def test_collect_go_terms_deduplicates_and_keeps_order():
    attributes_dict = {
        "ID": "P1",
        "Dbxref": "GO:0005886,InterPro:IPR000001",
        "Ontology_term": "GO:0035435,GO:0005886",
        "uf_ontology_term": "GO:0006817,GO:0035435",
    }
    result = collect_go_terms(attributes_dict)
    assert result == {
        "ID": "P1",
        "Dbxref": "InterPro:IPR000001,GO:0005886,GO:0035435,GO:0006817",
    }
