from bin.annotate_gff import get_amr, load_annotations
from bin.gff3_attributes import decode_value, parse_attributes


def test_get_amr_encodes_tsv_fields(tmp_path):
    amr_tsv = tmp_path / "amr.tsv"
    amr_tsv.write_text(
        "Protein id\tContig id\tStart\tStop\tStrand\tElement symbol\tElement name\tScope\t"
        "Type\tSubtype\tClass\tSubclass\tMethod\tOther\n"
        "P1\tc1\t1\t900\t+\taadE\taminoglycoside 6-adenylyltransferase, AadE; Ant(6)=1\tcore\t"
        "AMR\tAMR\tAMINOGLYCOSIDE\tSTREPTOMYCIN\tEXACTP\t-\n"
    )
    amr_annotations = get_amr(str(amr_tsv))

    attributes = parse_attributes(amr_annotations["P1"])
    assert attributes["amrfinderplus_element_name"] == (
        "aminoglycoside 6-adenylyltransferase%2C AadE%3B Ant(6)%3D1"
    )
    assert decode_value(attributes["amrfinderplus_element_name"]) == (
        "aminoglycoside 6-adenylyltransferase, AadE; Ant(6)=1"
    )
    assert attributes["drug_class"] == "AMINOGLYCOSIDE"


EGGNOG_HEADER = (
    "#query\tseed_ortholog\tevalue\tscore\teggNOG_OGs\tmax_annot_lvl\tCOG_category\tDescription"
    "\tPreferred_name\tGOs\tEC\tKEGG_ko\tKEGG_Pathway\tKEGG_Module\tKEGG_Reaction\tKEGG_rclass"
    "\tBRITE\tKEGG_TC\tCAZy\tBiGG_Reaction\tPFAMs\n"
)


def eggnog_row(protein, ko):
    cols = [protein, "seed", "1e-50", "100", "OG1", "Bacteria", "C", "desc", "name"]
    cols += ["GO:0005737", "-", ko] + ["-"] * 9
    return "\t".join(cols) + "\n"


def test_kegg_comes_from_kofam_not_eggnog(tmp_path):
    gff = tmp_path / "in.gff"
    gff.write_text(
        "##gff-version 3\n"
        + "".join(
            f"c1\tProkka\tCDS\t{1000 * i + 1}\t{1000 * i + 900}\t.\t+\t0\tID={p};locus_tag={p};product=x\n"
            for i, p in enumerate(["P1", "P2", "P3"])
        )
    )
    eggnog = tmp_path / "eggnog.tsv"
    eggnog.write_text(
        EGGNOG_HEADER + eggnog_row("P1", "ko:K99999") + eggnog_row("P2", "ko:K99999")
    )
    # P1: eggNOG and KOfam; P2: eggNOG only; P3: KOfam only
    kofam = tmp_path / "kos_per_protein.tsv"
    kofam.write_text("protein_id\tkos\nP1\tK00001,K00002\nP3\tK00003\n")

    _, main_gff, _, _ = load_annotations(
        str(gff),
        str(eggnog),
        None,
        None,
        None,
        None,
        None,
        None,
        None,
        None,
        str(kofam),
    )

    col9 = {
        parse_attributes(line.split("\t")[8])["ID"]: line.split("\t")[8]
        for lines in main_gff["c1"].values()
        for line in lines
    }
    attributes = {cds_id: parse_attributes(c) for cds_id, c in col9.items()}

    assert attributes["P1"]["kegg"] == "ko:K00001,ko:K00002"
    assert "kegg" not in attributes["P2"]  # eggNOG's KEGG_ko is no longer used
    assert attributes["P3"]["kegg"] == "ko:K00003"
    # the eggNOG fields are still added, with kegg in its usual place between cog and GO terms
    assert list(attributes["P1"])[-4:] == ["eggNOG", "cog", "kegg", "Ontology_term"]
    assert attributes["P2"]["Ontology_term"] == "GO:0005737"
