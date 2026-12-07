from bin.process_unifire_output import (
    collapse_keywords,
    combine_and_print,
    condense_dict,
)


def test_condense_dict_removes_duplicates_and_keeps_order():
    combined_dict = {
        "protein.recommendedName.fullName": [
            "Phosphate transport system permease protein PstC",
            "Phosphate transport system permease protein",
            "Phosphate transport system permease protein PstC",
        ],
        "xref.GO": ["GO:0005886", "GO:0035435", "GO:0005886"],
    }
    assert condense_dict(combined_dict) == {
        "protein.recommendedName.fullName": [
            "Phosphate transport system permease protein PstC",
            "Phosphate transport system permease protein",
        ],
        "xref.GO": ["GO:0005886", "GO:0035435"],
    }


def test_collapse_keywords_keeps_order():
    # "Membrane" is contained in "Cell membrane", so it is dropped as redundant
    keywords = ["Transport", "Phosphate transport", "Membrane", "Cell membrane"]
    assert collapse_keywords(keywords) == ["Phosphate transport", "Cell membrane"]


def test_combine_and_print_lists_unirule_names_first(tmp_path):
    gff = tmp_path / "in.gff"
    gff.write_text(
        "##gff-version 3\n"
        "c1\tProkka\tCDS\t1\t900\t.\t+\t0\tID=P1;locus_tag=P1;product=hypothetical protein\n"
    )
    arba = {"P1": {"protein.recommendedName.fullName": ["ARBA name"]}}
    unirule = {"P1": {"protein.recommendedName.fullName": ["UniRule name"]}}
    out = tmp_path / "out.gff"

    combine_and_print(arba, unirule, dict(), str(gff), str(out))

    col9 = out.read_text().splitlines()[-1].split("\t")[8]
    assert col9.endswith(";uf_prot_rec_fullname=UniRule name,ARBA name")


def test_combine_and_print_encodes_values_and_keeps_separators(tmp_path):
    gff = tmp_path / "in.gff"
    gff.write_text(
        "##gff-version 3\n"
        "c1\tProkka\tCDS\t1\t900\t.\t+\t0\tID=P1;locus_tag=P1;product=hypothetical protein\n"
    )
    unirule = {
        "P1": {
            "protein.recommendedName.fullName": ["Phosphate permease, subunit A"],
            "keyword": ["Transport;"],
        }
    }
    arba = {"P1": {"protein.recommendedName.fullName": ["Acyl-CoA:ACP=transferase"]}}
    out = tmp_path / "out.gff"

    combine_and_print(arba, unirule, dict(), str(gff), str(out))

    col9 = out.read_text().splitlines()[-1].split("\t")[8]
    # commas inside a name are encoded; the comma between the two names is the separator;
    # a trailing semicolon on a UniFIRE value is dropped
    assert (
        "uf_prot_rec_fullname=Phosphate permease%2C subunit A,Acyl-CoA:ACP%3Dtransferase"
        in col9
    )
    assert "uf_keyword=Transport" in col9
    assert "\\" not in col9
