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

import copy

import pytest

from bin.add_hypothetical_protein_descriptions import (
    GeneCaller,
    UnirefHit,
    add_uniref_attributes,
    classify_uniref_name,
    clean_up_function,
    get_function,
    insert_product_source,
    is_informative_uniref_name,
    keep_or_move_to_note,
    load_ipr,
    load_uniref_hits,
    main,
    move_function_to_note,
    parse_uniref_title,
)
from bin.gff3_attributes import parse_attributes

DIAMOND_HEADER = (
    "qseqid\tstitle\tqlen\tslen\tlength\tqcovhsp\tpident\tevalue\tbitscore\tscovhsp"
)


def diamond_line(
    acc, cluster, name, pident, evalue="1e-50", bitscore="300", qcov="100", scov="95.2"
):
    rep_id = cluster.split("_", 1)[1]
    stitle = f"{cluster} {name} n=3 Tax=Bacteroides TaxID=816 RepID={rep_id}_BACXX"
    return "\t".join(
        [acc, stitle, "200", "210", "200", qcov, str(pident), evalue, bitscore, scov]
    )


@pytest.fixture
def setup_data():
    eggnog_annot = {"my_id": "eggnog function"}
    attributes_dict = {
        "ID": "my_id",
        "product": "hypothetical protein",
        "protein_id": "protein id",
    }
    ipr_info = {
        "my_id": {
            "Family": {
                "NCBIFam": {
                    "match": 0.80,
                    "ipr_desc": "NCBI Fam function",
                    "sig_desc": "sig desc",
                    "level": 1,
                },
                "Pfam": {
                    "match": 0.90,
                    "ipr_desc": "Pfam Fam function",
                    "sig_desc": "sig desc",
                    "level": 0,
                },
            },
            "Domain": {
                "CDD": {
                    "match": 1.00,
                    "ipr_desc": "CDD Domain function",
                    "sig_desc": "sig desc",
                    "level": 0,
                }
            },
        }
    }
    ipr_memberdb_only = {
        "my_id": {
            "no_type": {
                "NCBIFam": {
                    "match": 0.80,
                    "ipr_desc": "NCBI Fam function",
                    "sig_desc": "sig desc",
                    "level": 2,
                },
                "Pfam": {
                    "match": 0.90,
                    "ipr_desc": "Pfam Fam function",
                    "sig_desc": "sig desc",
                    "level": 0,
                },
            },
        }
    }
    return eggnog_annot, attributes_dict, ipr_info, ipr_memberdb_only


def test_get_function_ncbifam_priority(setup_data):
    eggnog_annot, attributes_dict, ipr_info, ipr_memberdb_only = setup_data
    result = get_function(
        "my_id",
        attributes_dict,
        eggnog_annot,
        ipr_info,
        ipr_memberdb_only,
        GeneCaller.PROKKA,
    )
    assert result == ("NCBI Fam function", "InterPro(NCBIFam)")


def test_get_function_level_priority(setup_data):
    eggnog_annot, attributes_dict, ipr_info, ipr_memberdb_only = setup_data
    ipr_test = copy.deepcopy(ipr_info)
    ipr_test["my_id"]["Family"]["Pfam"].update({"level": 1})
    result = get_function(
        "my_id",
        attributes_dict,
        eggnog_annot,
        ipr_test,
        ipr_memberdb_only,
        GeneCaller.PROKKA,
    )
    assert result == ("Pfam Fam function", "InterPro(Pfam)")


def test_get_function_level_eggnog(setup_data):
    eggnog_annot, attributes_dict, _, _ = setup_data
    result = get_function(
        "my_id", attributes_dict, eggnog_annot, {}, {}, GeneCaller.PROKKA
    )
    assert result == ("eggnog function", "eggNOG")


def test_get_function_level_pfam_overtake(setup_data):
    eggnog_annot, attributes_dict, ipr_info, ipr_memberdb_only = setup_data
    ipr_test = copy.deepcopy(ipr_info)
    del ipr_test["my_id"]["Family"]["NCBIFam"]
    ipr_test["my_id"]["Family"].update({"CDD": ipr_test["my_id"]["Domain"]["CDD"]})
    result = get_function(
        "my_id",
        attributes_dict,
        eggnog_annot,
        ipr_test,
        ipr_memberdb_only,
        GeneCaller.PROKKA,
    )
    assert result == ("Pfam Fam function", "InterPro(Pfam)")


def test_get_function_level_pfam_overtake_rejected(setup_data):
    eggnog_annot, attributes_dict, ipr_info, ipr_memberdb_only = setup_data
    ipr_test = copy.deepcopy(ipr_info)
    del ipr_test["my_id"]["Family"]["NCBIFam"]
    ipr_test["my_id"]["Family"].update({"CDD": ipr_test["my_id"]["Domain"]["CDD"]})
    ipr_test["my_id"]["Family"]["CDD"].update({"level": 1})
    result = get_function(
        "my_id",
        attributes_dict,
        eggnog_annot,
        ipr_test,
        ipr_memberdb_only,
        GeneCaller.PROKKA,
    )
    assert result == ("CDD Domain function", "InterPro(CDD)")


def test_insert_product_source(setup_data):
    _, attributes_dict, _, _ = setup_data
    product_source = "UniFIRE"
    result = insert_product_source(attributes_dict, product_source)
    assert result == {
        "ID": "my_id",
        "product": "hypothetical protein",
        "product_source": "UniFIRE",
        "protein_id": "protein id",
    }


def test_clean_up_function_domain():
    func = "ATPase, nucleotide binding domain"
    result = clean_up_function(func)
    assert result == "ATPase, nucleotide binding domain-containing protein"


def test_clean_up_function_no_change():
    func = "Ribosomal protein L23/L15e core domain superfamily"
    result = clean_up_function(func)
    assert result == func


def test_clean_up_function_add_protein():
    func = "Ribosomal L23/L15e core domain superfamily"
    result = clean_up_function(func)
    assert result == "Ribosomal L23/L15e core domain superfamily protein"


def test_keep_or_move_to_note_sentence():
    func = "This is a protein"
    result = keep_or_move_to_note(
        func, "eggNOG", {"ID": "123", "locus_tag": "locus_tag"}, GeneCaller.PROKKA
    )
    assert result == (
        "hypothetical protein",
        "prokka",
        {"ID": "123", "locus_tag": "locus_tag", "Note": "eggNOG:This is a protein"},
    )


def test_keep_or_move_to_note_correct():
    func = "ABC-hydrolase interfering protein with extra large domain"
    result = keep_or_move_to_note(
        func, "eggNOG", {"ID": "123", "locus_tag": "locus_tag"}, GeneCaller.PROKKA
    )
    assert result == (
        func,
        "eggNOG",
        {"ID": "123", "locus_tag": "locus_tag"},
    )


def test_move_function_to_note_with_existing_note():
    col9_with_note = ";".join(
        [
            "ID=BU_ATCC8492_03165",
            "locus_tag=BU_ATCC8492_03165",
            "Note=UPF0056 inner membrane protein YhgN",
            "product=NAAT family transporter",
            "product_source=NCBIfam",
            "eggNOG=585543.HMPREF0969_01099",
        ]
    )

    col9_dict = parse_attributes(col9_with_note)

    expected_result = {
        "ID": "BU_ATCC8492_03165",
        "locus_tag": "BU_ATCC8492_03165",
        "Note": "UPF0056 inner membrane protein YhgN, eggNOG:some function",
        "product": "NAAT family transporter",
        "product_source": "NCBIfam",
        "eggNOG": "585543.HMPREF0969_01099",
    }

    result = move_function_to_note("some function", col9_dict)
    assert result == expected_result


def test_move_function_to_note_with_no_note():
    col9_no_note = ";".join(
        [
            "ID=BU_ATCC8492_00043",
            "inference=ab initio prediction:Prodigal:002006",
            "locus_tag=BU_ATCC8492_00043",
            "product=Protein of unknown function DUF2961",
            "product_source=InterPro(Pfam)",
            "eggNOG=411479.BACUNI_03969",
        ]
    )
    col9_dict = parse_attributes(col9_no_note)
    expected_result = {
        "ID": "BU_ATCC8492_00043",
        "inference": "ab initio prediction:Prodigal:002006",
        "locus_tag": "BU_ATCC8492_00043",
        "Note": "eggNOG:some function",
        "product": "Protein of unknown function DUF2961",
        "product_source": "InterPro(Pfam)",
        "eggNOG": "411479.BACUNI_03969",
    }
    result = move_function_to_note("some function", col9_dict)
    assert result == expected_result


def test_move_function_to_note_encodes_reserved_characters():
    col9_dict = {"ID": "P1", "locus_tag": "P1", "Note": "existing note"}
    result = move_function_to_note("Converts A=B; uses C, D & E", col9_dict)
    assert result["Note"] == "existing note, eggNOG:Converts A%3DB%3B uses C%2C D %26 E"


def test_main_note_from_eggnog_keeps_gff_parseable(tmp_path):
    gff_in = tmp_path / "in.gff"
    gff_in.write_text(
        "##gff-version 3\n"
        "c1\tProkka\tCDS\t1\t300\t.\t+\t0\t"
        "ID=P1;locus_tag=P1;product=hypothetical protein\n"
    )
    eggnog = tmp_path / "eggnog.tsv"
    eggnog.write_text(
        "#query\tseed\tevalue\tscore\tog\tmax\tcat\tdesc\n"
        "P1\tx\t1e-50\t100\tog\tx\tS\tThis enzyme catalyzes A=B; see also C\n"
    )
    gff_out = tmp_path / "out.gff"
    main(None, None, None, str(eggnog), str(gff_in), str(gff_out))

    col9 = gff_out.read_text().splitlines()[-1].split("\t")[8]
    attributes = parse_attributes(col9)
    assert attributes["Note"] == "eggNOG:This enzyme catalyzes A%3DB%3B see also C"
    assert attributes["product"] == "hypothetical protein"
    assert attributes["product_source"] == "prokka"


# ---------------------------------------------------------------------------
# UniRef
# ---------------------------------------------------------------------------


def ips_line(acc, db, signature, start, end, ipr_acc, ipr_desc, length=1000):
    return "\t".join(
        [
            acc,
            "md5",
            str(length),
            db,
            signature,
            f"{signature} name",
            str(start),
            str(end),
        ]
        + ["1e-30", "T", "date", ipr_acc, ipr_desc]
    )


@pytest.mark.parametrize(
    "end, kept",
    [(1000, True), (800, True), (799, False), (100, False)],
)
def test_load_ipr_family_needs_80_percent_coverage(tmp_path, end, kept):
    ips = tmp_path / "ips.tsv"
    ips.write_text(
        ips_line("P1", "Pfam", "PF03534", 1, end, "IPR000001", "SpvB") + "\n"
    )

    ipr_info, _ = load_ipr(str(ips), {"IPR000001": "Family"}, {"IPR000001": 0})

    assert ("P1" in ipr_info) == kept


def test_load_ipr_family_cutoff_does_not_apply_to_other_types(tmp_path):
    # 15% coverage: too short for a Family, fine for a Domain, a Homologous superfamily or an
    # unintegrated signature
    ips = tmp_path / "ips.tsv"
    ips.write_text(
        "\n".join(
            [
                ips_line("P1", "Pfam", "PF00001", 1, 150, "IPR000001", "A family"),
                ips_line("P1", "CDD", "cd00002", 1, 150, "IPR000002", "A domain"),
                ips_line(
                    "P1", "Gene3D", "G3DSA:1", 1, 150, "IPR000003", "A superfamily"
                ),
                ips_line("P1", "NCBIfam", "NF000004", 1, 150, "-", "-"),
            ]
        )
        + "\n"
    )
    ipr_types = {
        "IPR000001": "Family",
        "IPR000002": "Domain",
        "IPR000003": "Homologous_superfamily",
    }
    levels = {acc: 0 for acc in ipr_types}

    ipr_info, ipr_memberdb_only = load_ipr(str(ips), ipr_types, levels)

    assert set(ipr_info["P1"]) == {"Domain", "Homologous_superfamily"}
    assert set(ipr_memberdb_only["P1"]["no_type"]) == {"NCBIfam"}


def test_main_short_family_hit_falls_through_to_eggnog(tmp_path):
    gff = tmp_path / "in.gff"
    gff.write_text(
        "##gff-version 3\n"
        "contig_1\tProdigal:002006\tCDS\t1\t3000\t.\t+\t0\t"
        "ID=LOC_00001;locus_tag=LOC_00001;product=hypothetical protein\n"
    )
    # an SpvB-like region covering 10% of a 1,000-residue protein
    ips = tmp_path / "ips.tsv"
    ips.write_text(
        ips_line(
            "LOC_00001",
            "Pfam",
            "PF03534",
            1,
            100,
            "IPR000001",
            "Salmonella virulence plasmid 65kDa B protein",
        )
        + "\n"
    )
    entries = tmp_path / "entry.list"
    entries.write_text("ENTRY_AC\tENTRY_TYPE\tENTRY_NAME\nIPR000001\tFamily\tSpvB\n")
    hierarchy = tmp_path / "hierarchy.txt"
    hierarchy.write_text("IPR000001::SpvB::\n")
    eggnog = tmp_path / "eggnog.tsv"
    eggnog.write_text(
        "#query\tseed\tevalue\tscore\tog\tmax\tcat\tdesc\n"
        "LOC_00001\tx\t1e-50\t100\tog\tx\tS\tRHS repeat protein\n"
    )
    out = tmp_path / "out.gff"

    main(str(entries), str(ips), str(hierarchy), str(eggnog), str(gff), str(out))

    attributes = parse_attributes(out.read_text().splitlines()[-1].split("\t")[8])
    assert attributes["product_source"] == "eggNOG"
    assert attributes["product"] == "RHS repeat protein"


def test_parse_uniref_title():
    stitle = (
        "UniRef90_A0A849BTK1 NAD(+)--protein-arginine ADP-ribosyltransferase n=1 "
        "Tax=Nocardia uniformis TaxID=53432 RepID=A0A849BTK1_9NOCA"
    )
    assert parse_uniref_title(stitle) == (
        "UniRef90_A0A849BTK1",
        "NAD(+)--protein-arginine ADP-ribosyltransferase",
    )


def test_parse_uniref_title_strips_fragment():
    stitle = (
        "UniRef50_A0A949BZA8 Adenylate kinase (Fragment) n=2 "
        "Tax=Omnitrophica bacterium TaxID=2035772 RepID=A0A949BZA8_UNCOM"
    )
    assert parse_uniref_title(stitle) == ("UniRef50_A0A949BZA8", "Adenylate kinase")


def test_parse_uniref_title_not_uniref():
    assert parse_uniref_title("sp|P0A7B8|KAD_ECOLI Adenylate kinase") is None


@pytest.mark.parametrize(
    "name",
    [
        "Uncharacterized protein",
        "uncharacterized protein",
        "Putative uncharacterized protein",
        "Uncharacterised protein",
        "Uncharacterized protein YhgN",
        "Uncharacterized conserved protein",
        "Uncharacterized protein conserved in bacteria",
        "Uncharacterized oxidoreductase YdgJ",
        "Hypothetical protein",
        "hypothetical protein",
        "Conserved hypothetical protein",
        "Predicted hypothetical protein",
        "Protein of unknown function",
        "Protein of unknown function DUF1232",
        "Domain of unknown function",
        "Predicted protein",
        "Unknown protein",
        "DUF4974 domain-containing protein",
        "DUF1016 family protein",
        "Conserved protein",
        "Protein YhgN",
        "Putative protein YdfX",
        "ORF123",
        "Orf12 protein",
        "Gp45",
        "gp 7",
        # localisation-only names are not informative either; they are kept as weak hits instead
        "Exported protein",
        "Membrane protein",
        "Lipoprotein",
        "",
    ],
)
def test_uninformative_uniref_names(name):
    assert not is_informative_uniref_name(name)


@pytest.mark.parametrize(
    "name",
    [
        "Adenylate kinase",
        "Ig-like domain-containing protein",
        "SusC/RagA family TonB-linked outer membrane protein",
        "UPF0056 inner membrane protein YhgN",
        "Putative ABC transporter permease",
        # contain a localisation word but also say what the protein is or does
        "Outer membrane protein A",
        "Outer membrane protein assembly factor BamA",
        "Membrane protein insertase YidC",
        "Lipoprotein signal peptidase",
        "Outer membrane lipoprotein carrier protein LolA",
        "Secreted effector protein",
        "Cell surface glycoprotein",
        "Periplasmic binding protein",
        "Membrane transport protein",
        "Protein TolB",
        "ORF1ab polyprotein",
        "Gp45 tail fiber protein",
    ],
)
def test_informative_uniref_names(name):
    assert is_informative_uniref_name(name)


def test_load_uniref_hits_filters_and_picks_best_informative_hit(tmp_path):
    tsv = tmp_path / "hits.tsv"
    tsv.write_text(
        "\n".join(
            [
                DIAMOND_HEADER,
                # best score is uninformative, so the next named hit is used
                diamond_line(
                    "p1", "UniRef90_AAA", "Uncharacterized protein", 99, bitscore="500"
                ),
                diamond_line(
                    "p1",
                    "UniRef90_BBB",
                    "Adenylate kinase",
                    95,
                    bitscore="450",
                    qcov="98.5",
                    scov="97.1",
                ),
                diamond_line(
                    "p1", "UniRef90_CCC", "Guanylate kinase", 94, bitscore="400"
                ),
                # below the identity cutoff
                diamond_line("p2", "UniRef90_DDD", "Thioredoxin", 49.9),
                # e-value too high
                diamond_line("p3", "UniRef90_EEE", "Thioredoxin", 99, evalue="1e-5"),
                # only uninformative hits
                diamond_line("p4", "UniRef90_FFF", "Hypothetical protein", 99),
                # higher score later in the file wins
                diamond_line("p5", "UniRef90_GGG", "Ferredoxin", 92, bitscore="100"),
                diamond_line("p5", "UniRef90_HHH", "Rubredoxin", 98, bitscore="200"),
            ]
        )
        + "\n"
    )
    informative, weak = load_uniref_hits(str(tsv))
    assert informative == {
        "p1": UnirefHit("Adenylate kinase", "UniRef90_BBB", "95", "98.5", "97.1"),
        "p5": UnirefHit("Rubredoxin", "UniRef90_HHH", "98", "100", "95.2"),
    }
    assert weak == {}


def test_load_uniref_hits_identity_cutoff_is_50_and_inclusive(tmp_path):
    tsv = tmp_path / "hits.tsv"
    tsv.write_text(
        "\n".join(
            [
                diamond_line("p1", "UniRef90_AAA", "Thioredoxin", "50.0"),
                diamond_line("p2", "UniRef90_BBB", "Thioredoxin", "49.9"),
            ]
        )
        + "\n"
    )
    informative, _ = load_uniref_hits(str(tsv))
    assert informative == {
        "p1": UnirefHit("Thioredoxin", "UniRef90_AAA", "50.0", "100", "95.2")
    }


def test_load_uniref_hits_empty_or_missing(tmp_path):
    empty = tmp_path / "empty.tsv"
    empty.write_text("")
    assert load_uniref_hits(str(empty)) == ({}, {})
    assert load_uniref_hits(None) == ({}, {})


@pytest.fixture
def uniref_hits():
    uniref90 = {
        "my_id": UnirefHit("UniRef90 function", "UniRef90_AAA", "95", "100", "99")
    }
    uniref50 = {
        "my_id": UnirefHit("UniRef50 function", "UniRef50_BBB", "60", "90", "85")
    }
    return uniref90, uniref50


def call_get_function(attributes_dict, eggnog, ipr, memberdb, uniref90, uniref50):
    return get_function(
        "my_id",
        attributes_dict,
        eggnog,
        ipr,
        memberdb,
        GeneCaller.PROKKA,
        uniref90,
        uniref50,
    )


def test_get_function_unifire_beats_uniref(setup_data, uniref_hits):
    eggnog_annot, attributes_dict, ipr_info, ipr_memberdb_only = setup_data
    attributes = dict(attributes_dict, uf_prot_rec_fullname="UniFIRE function")
    result = call_get_function(
        attributes, eggnog_annot, ipr_info, ipr_memberdb_only, *uniref_hits
    )
    assert result == ("UniFIRE function", "UniFIRE")


def test_get_function_unifire_uses_first_of_several_names(setup_data):
    eggnog_annot, attributes_dict, ipr_info, ipr_memberdb_only = setup_data
    # several names are separated by unencoded commas; an encoded comma is part of a name
    attributes = dict(
        attributes_dict,
        uf_prot_rec_fullname="Phosphate permease%2C subunit A,Phosphate permease",
    )
    result = get_function(
        "my_id",
        attributes,
        eggnog_annot,
        ipr_info,
        ipr_memberdb_only,
        GeneCaller.PROKKA,
    )
    assert result == ("Phosphate permease%2C subunit A", "UniFIRE")


def test_get_function_interpro_family_beats_uniref90(setup_data, uniref_hits):
    eggnog_annot, attributes_dict, ipr_info, ipr_memberdb_only = setup_data
    result = call_get_function(
        attributes_dict, eggnog_annot, ipr_info, ipr_memberdb_only, *uniref_hits
    )
    assert result == ("NCBI Fam function", "InterPro(NCBIFam)")


def test_get_function_uniref90_beats_interpro_domain(setup_data, uniref_hits):
    eggnog_annot, attributes_dict, ipr_info, ipr_memberdb_only = setup_data
    ipr_test = copy.deepcopy(ipr_info)
    del ipr_test["my_id"]["Family"]
    result = call_get_function(
        attributes_dict, eggnog_annot, ipr_test, ipr_memberdb_only, *uniref_hits
    )
    assert result == ("UniRef90 function", "UniRef90")


def test_get_function_interpro_domain_beats_uniref50(setup_data, uniref_hits):
    eggnog_annot, attributes_dict, ipr_info, ipr_memberdb_only = setup_data
    ipr_test = copy.deepcopy(ipr_info)
    del ipr_test["my_id"]["Family"]
    _, uniref50 = uniref_hits
    result = call_get_function(
        attributes_dict, eggnog_annot, ipr_test, ipr_memberdb_only, {}, uniref50
    )
    assert result == ("CDD Domain function", "InterPro(CDD)")


def test_get_function_memberdb_beats_uniref50(setup_data, uniref_hits):
    eggnog_annot, attributes_dict, _, ipr_memberdb_only = setup_data
    _, uniref50 = uniref_hits
    result = call_get_function(
        attributes_dict, eggnog_annot, {}, ipr_memberdb_only, {}, uniref50
    )
    assert result == ("NCBI Fam function", "InterPro(NCBIFam)")


def test_get_function_uniref50_beats_superfamily_and_eggnog(setup_data, uniref_hits):
    eggnog_annot, attributes_dict, _, _ = setup_data
    _, uniref50 = uniref_hits
    ipr_superfamily = {
        "my_id": {
            "Homologous_superfamily": {
                "SUPERFAMILY": {
                    "match": 0.9,
                    "ipr_desc": "Superfamily function",
                    "sig_desc": "sig desc",
                    "level": 0,
                }
            }
        }
    }
    result = call_get_function(
        attributes_dict, eggnog_annot, ipr_superfamily, {}, {}, uniref50
    )
    assert result == ("UniRef50 function", "UniRef50")


def test_get_function_fast_mode_uniref_order(setup_data, uniref_hits):
    # --fast: no InterProScan or UniFIRE, so UniRef90 > UniRef50 > eggNOG
    eggnog_annot, attributes_dict, _, _ = setup_data
    uniref90, uniref50 = uniref_hits
    assert call_get_function(
        attributes_dict, eggnog_annot, {}, {}, uniref90, uniref50
    ) == ("UniRef90 function", "UniRef90")
    assert call_get_function(attributes_dict, eggnog_annot, {}, {}, {}, uniref50) == (
        "UniRef50 function",
        "UniRef50",
    )
    assert call_get_function(attributes_dict, eggnog_annot, {}, {}, {}, {}) == (
        "eggnog function",
        "eggNOG",
    )


# ---------------------------------------------------------------------------
# Weak (localisation-only) UniRef names
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    "name, expected",
    [
        ("Exported protein", "weak"),
        ("Putative secreted protein", "weak"),
        ("Integral membrane protein", "weak"),
        ("Conserved membrane protein", "weak"),
        ("Cell wall-anchored protein", "weak"),
        ("Lipoprotein", "weak"),
        ("Outer membrane lipoprotein", "weak"),
        ("Uncharacterized membrane protein", "uninformative"),
        ("Conserved protein", "uninformative"),
        ("Hypothetical protein", "uninformative"),
        ("", "uninformative"),
        ("Outer membrane protein A", "informative"),
        ("Lipoprotein signal peptidase", "informative"),
        ("SusC/RagA family TonB-linked outer membrane protein", "informative"),
    ],
)
def test_classify_uniref_name(name, expected):
    assert classify_uniref_name(name) == expected


def test_load_uniref_hits_keeps_weak_names_separately(tmp_path):
    tsv = tmp_path / "uniref90.tsv"
    tsv.write_text(
        "\n".join(
            [
                DIAMOND_HEADER,
                # weak name with the best score, then an informative one: the informative
                # one is used at the normal level, the weak one is kept as a fallback
                diamond_line("P1", "UniRef90_A1", "Lipoprotein", 95, bitscore="500"),
                diamond_line(
                    "P1", "UniRef90_A2", "SusD family protein", 60, bitscore="200"
                ),
                # weak names only: the best-scoring weak name is the fallback
                diamond_line(
                    "P2", "UniRef90_B1", "Exported protein", 80, bitscore="300"
                ),
                diamond_line(
                    "P2", "UniRef90_B2", "Membrane protein", 90, bitscore="400"
                ),
                # uninformative names are dropped entirely
                diamond_line("P3", "UniRef90_C1", "Uncharacterized protein", 99),
            ]
        )
        + "\n"
    )
    informative, weak = load_uniref_hits(str(tsv))
    assert {acc: hit.cluster for acc, hit in informative.items()} == {
        "P1": "UniRef90_A2"
    }
    assert {acc: hit.cluster for acc, hit in weak.items()} == {
        "P1": "UniRef90_A1",
        "P2": "UniRef90_B2",
    }


@pytest.fixture
def weak_uniref_hits():
    uniref90_weak = {
        "my_id": UnirefHit("Lipoprotein", "UniRef90_WWW", "92", "98", "97")
    }
    uniref50_weak = {
        "my_id": UnirefHit("Membrane protein", "UniRef50_VVV", "55", "90", "88")
    }
    return uniref90_weak, uniref50_weak


def call_get_function_with_weak(
    attributes_dict, eggnog, ipr, memberdb, uniref90_weak, uniref50_weak
):
    return get_function(
        "my_id",
        attributes_dict,
        eggnog,
        ipr,
        memberdb,
        GeneCaller.PROKKA,
        {},
        {},
        uniref90_weak,
        uniref50_weak,
    )


def test_get_function_interpro_domain_beats_weak_uniref(setup_data, weak_uniref_hits):
    eggnog_annot, attributes_dict, ipr_info, _ = setup_data
    ipr_domain_only = {"my_id": {"Domain": ipr_info["my_id"]["Domain"]}}
    result = call_get_function_with_weak(
        attributes_dict, eggnog_annot, ipr_domain_only, {}, *weak_uniref_hits
    )
    assert result == ("CDD Domain function", "InterPro(CDD)")


def test_get_function_eggnog_beats_weak_uniref(setup_data, weak_uniref_hits):
    eggnog_annot, attributes_dict, _, _ = setup_data
    result = call_get_function_with_weak(
        attributes_dict, eggnog_annot, {}, {}, *weak_uniref_hits
    )
    assert result == ("eggnog function", "eggNOG")


def test_get_function_weak_uniref_is_last_resort(setup_data, weak_uniref_hits):
    _, attributes_dict, _, _ = setup_data
    uniref90_weak, uniref50_weak = weak_uniref_hits
    assert call_get_function_with_weak(
        attributes_dict, {}, {}, {}, uniref90_weak, uniref50_weak
    ) == ("Lipoprotein", "UniRef90(weak)")
    assert call_get_function_with_weak(
        attributes_dict, {}, {}, {}, {}, uniref50_weak
    ) == ("Membrane protein", "UniRef50(weak)")
    assert call_get_function_with_weak(attributes_dict, {}, {}, {}, {}, {}) == (
        "hypothetical protein",
        "prokka",
    )


def test_main_weak_uniref_fallback(tmp_path):
    gff = tmp_path / "in.gff"
    gff.write_text(
        "##gff-version 3\n"
        "contig_1\tProdigal:002006\tCDS\t1\t300\t.\t+\t0\t"
        "ID=LOC_00001;locus_tag=LOC_00001;product=hypothetical protein\n"
        "contig_1\tProdigal:002006\tCDS\t400\t700\t.\t+\t0\t"
        "ID=LOC_00002;locus_tag=LOC_00002;product=hypothetical protein\n"
        "contig_1\tProdigal:002006\tCDS\t800\t1100\t.\t+\t0\t"
        "ID=LOC_00003;locus_tag=LOC_00003;product=hypothetical protein\n"
    )
    # LOC_00002: eggNOG gives a usable name, which wins over the weak UniRef name
    # LOC_00003: eggNOG gives a sentence, which goes to Note; the weak UniRef name is used instead
    eggnog = tmp_path / "eggnog.tsv"
    eggnog.write_text(
        "#query\tseed\tevalue\tscore\tog\tmax\tcat\tdesc\n"
        "LOC_00002\tx\t1e-50\t100\tog\tx\tS\tSusD family protein\n"
        "LOC_00003\tx\t1e-50\t100\tog\tx\tS\tThis protein is involved in transport\n"
    )
    uniref90 = tmp_path / "uniref90.tsv"
    uniref90.write_text(
        "\n".join(
            [
                DIAMOND_HEADER,
                diamond_line("LOC_00001", "UniRef90_A1", "Lipoprotein", 91, qcov="97"),
                diamond_line("LOC_00002", "UniRef90_A2", "Exported protein", 88),
                diamond_line("LOC_00003", "UniRef90_A3", "Membrane protein", 85),
            ]
        )
        + "\n"
    )
    out = tmp_path / "out.gff"
    main(None, None, None, str(eggnog), str(gff), str(out), uniref90_file=str(uniref90))

    # the internal "(weak)" label never reaches the output
    assert "(weak)" not in out.read_text()
    rows = [line.split("\t")[8] for line in out.read_text().splitlines()[1:]]
    attributes = [parse_attributes(col9) for col9 in rows]

    assert attributes[0]["product"] == "Lipoprotein"
    assert attributes[0]["product_source"] == "UniRef90"
    assert attributes[0]["Dbxref"] == "UniRef:UniRef90_A1"
    assert attributes[0]["uniref_identity"] == "91"
    assert attributes[0]["uniref_qcov"] == "97"

    assert attributes[1]["product"] == "SusD family protein"
    assert attributes[1]["product_source"] == "eggNOG"
    assert "Dbxref" not in attributes[1]

    assert attributes[2]["product"] == "Membrane protein"
    assert attributes[2]["product_source"] == "UniRef90"
    assert attributes[2]["Note"] == "eggNOG:This protein is involved in transport"
    assert attributes[2]["Dbxref"] == "UniRef:UniRef90_A3"


def test_main_writes_uniref_product_and_hit_attributes(tmp_path):
    prodigal = "inference=ab initio prediction:Prodigal:002006"
    gff = tmp_path / "in.gff"
    gff.write_text(
        "\n".join(
            [
                "##gff-version 3",
                f"contig_1\tProdigal:002006\tCDS\t1\t300\t.\t+\t0\t"
                f"ID=LOC_00001;{prodigal};locus_tag=LOC_00001;product=hypothetical protein",
                f"contig_1\tProdigal:002006\tCDS\t400\t700\t.\t+\t0\t"
                f"ID=LOC_00002;{prodigal};locus_tag=LOC_00002;product=hypothetical protein",
                f"contig_1\tProdigal:002006\tCDS\t800\t1100\t.\t+\t0\t"
                f"ID=LOC_00003;{prodigal};locus_tag=LOC_00003;product=hypothetical protein",
                "contig_1\tProdigal:002006\tCDS\t1200\t1500\t.\t+\t0\t"
                "ID=LOC_00004;locus_tag=LOC_00004;product=Adenylate kinase",
            ]
        )
        + "\n"
    )
    eggnog = tmp_path / "eggnog.tsv"
    eggnog.write_text("#query\tseed_ortholog\tevalue\n")
    uniref90 = tmp_path / "uniref90.tsv"
    uniref90.write_text(
        "\n".join(
            [
                DIAMOND_HEADER,
                diamond_line(
                    "LOC_00001",
                    "UniRef90_A0A1",
                    "Thioredoxin; reductase",
                    97.3,
                    qcov="99.1",
                    scov="96.4",
                ),
                diamond_line(
                    "LOC_00003", "UniRef90_A0A3", "Uncharacterized protein", 99
                ),
                diamond_line("LOC_00004", "UniRef90_A0A4", "Something else", 97),
            ]
        )
        + "\n"
    )
    uniref50 = tmp_path / "uniref50.tsv"
    uniref50.write_text(
        "\n".join(
            [
                DIAMOND_HEADER,
                diamond_line("LOC_00001", "UniRef50_B0B1", "Thioredoxin-like", 60),
                diamond_line(
                    "LOC_00002",
                    "UniRef50_B0B2",
                    "Ferredoxin",
                    61.5,
                    qcov="88",
                    scov="90.3",
                ),
                diamond_line("LOC_00003", "UniRef50_B0B3", "Hypothetical protein", 70),
            ]
        )
        + "\n"
    )
    out = tmp_path / "out.gff"

    main(
        None,
        None,
        None,
        str(eggnog),
        str(gff),
        str(out),
        GeneCaller.PROKKA,
        str(uniref90),
        str(uniref50),
    )

    lines = [line for line in out.read_text().splitlines() if not line.startswith("#")]
    col9 = [line.split("\t")[8] for line in lines]
    assert col9[0] == (
        f"ID=LOC_00001;{prodigal};locus_tag=LOC_00001;"
        "product=Thioredoxin%3B reductase;product_source=UniRef90;Dbxref=UniRef:UniRef90_A0A1;"
        "uniref_identity=97.3;uniref_qcov=99.1;uniref_scov=96.4"
    )
    assert col9[1] == (
        f"ID=LOC_00002;{prodigal};locus_tag=LOC_00002;"
        "product=Ferredoxin;product_source=UniRef50;Dbxref=UniRef:UniRef50_B0B2;"
        "uniref_identity=61.5;uniref_qcov=88;uniref_scov=90.3"
    )
    # only uncharacterised/hypothetical names were found, so nothing is transferred
    assert col9[2] == (
        f"ID=LOC_00003;{prodigal};locus_tag=LOC_00003;"
        "product=hypothetical protein;product_source=prokka"
    )
    # proteins already named by the gene caller are untouched
    assert col9[3] == (
        "ID=LOC_00004;locus_tag=LOC_00004;product=Adenylate kinase;product_source=prokka"
    )


def test_add_uniref_attributes_appends_to_existing_dbxref():
    # e.g. Bakta output, which already has cross-references
    attributes = {
        "ID": "p1",
        "Dbxref": "SO:0001217,UniParc:UPI0001",
        "product": "Adenylate kinase",
        "product_source": "UniRef90",
        "locus_tag": "p1",
    }
    hit = UnirefHit("Adenylate kinase", "UniRef90_AAA", "95", "100", "99")
    assert add_uniref_attributes(attributes, hit) == {
        "ID": "p1",
        "Dbxref": "SO:0001217,UniParc:UPI0001,UniRef:UniRef90_AAA",
        "product": "Adenylate kinase",
        "product_source": "UniRef90",
        "uniref_identity": "95",
        "uniref_qcov": "100",
        "uniref_scov": "99",
        "locus_tag": "p1",
    }


def test_add_uniref_attributes_does_not_duplicate_dbxref():
    attributes = {
        "ID": "p1",
        "Dbxref": "UniRef:UniRef50_BBB,SO:0001217",
        "product": "Ferredoxin",
        "product_source": "UniRef50",
    }
    hit = UnirefHit("Ferredoxin", "UniRef50_BBB", "60", "90", "85")
    result = add_uniref_attributes(attributes, hit)
    assert result["Dbxref"] == "UniRef:UniRef50_BBB,SO:0001217"
    assert result["uniref_scov"] == "85"
