"""
Runs the column 9 scripts of the ANNOTATE_GFF module in the order the module runs them and checks
that names with GFF3 reserved characters come out percent-encoded, readable by a standard GFF3
parser and decodable back to the original text, with nothing escaped twice.
"""

from urllib.parse import unquote

import pytest

from bin import (
    add_hypothetical_protein_descriptions,
    add_interpro_descriptions,
    prepare_gff_for_conversion,
    process_unifire_output,
)


def standard_gff3_attributes(col9):
    # the GFF3 spec: ";" separates attributes, the first "=" separates tag and value,
    # "," separates multiple values, and anything else reserved is percent-encoded
    attributes = dict(item.split("=", 1) for item in col9.split(";"))
    return {
        tag: [unquote(v) for v in value.split(",")] for tag, value in attributes.items()
    }


@pytest.fixture
def outputs(tmp_path):
    rows = [
        ("P1", "ID=P1;locus_tag=P1;product=hypothetical protein"),
        ("P2", "ID=P2;locus_tag=P2;product=hypothetical protein"),
        ("P3", "ID=P3;locus_tag=P3;product=hypothetical protein"),
        ("P4", "ID=P4;locus_tag=P4;product=hypothetical protein"),
        (
            "P5",
            "ID=P5;locus_tag=P5;product=DNA-binding protein%2C HU family;interpro=IPR000002",
        ),
    ]
    gff = tmp_path / "in.gff"
    gff.write_text(
        "##gff-version 3\n"
        + "".join(
            f"c1\tProkka\tCDS\t{1000 * i + 1}\t{1000 * i + 900}\t.\t+\t0\t{col9}\n"
            for i, (_, col9) in enumerate(rows)
        )
    )
    header = "Evidence\tProteinId\tAnnotationType\tValue\n"
    (tmp_path / "unirule.tsv").write_text(
        header
        + "UR1\tP1\tprotein.recommendedName.fullName\tPhosphate permease, subunit A\n"
    )
    (tmp_path / "arba.tsv").write_text(
        header
        + "ARBA1\tP2\tprotein.recommendedName.fullName\tAcyl-CoA:ACP=transferase\n"
    )
    (tmp_path / "pirsr.tsv").write_text(header)
    (tmp_path / "eggnog.tsv").write_text(
        "#q\ts\te\tsc\tog\tm\tc\tdesc\n"
        "P3\tx\t1e-50\t1\to\tx\tS\tATP synthase F0, A subunit\n"
        "P4\tx\t1e-50\t1\to\tx\tS\tThis protein is involved in A=B; C & D transport\n"
    )
    (tmp_path / "entry.list").write_text(
        "ENTRY_AC\tENTRY_TYPE\tENTRY_NAME\nIPR000002\tDomain\tTwo-component system; sensor & kinase\n"
    )

    process_unifire_output.main(
        str(tmp_path / "arba.tsv"),
        str(tmp_path / "unirule.tsv"),
        str(tmp_path / "pirsr.tsv"),
        str(gff),
        str(tmp_path / "with_unifire.gff"),
    )
    add_hypothetical_protein_descriptions.main(
        None,
        None,
        None,
        str(tmp_path / "eggnog.tsv"),
        str(tmp_path / "with_unifire.gff"),
        str(tmp_path / "annotations.gff"),
    )
    prepare_gff_for_conversion.main(
        str(tmp_path / "annotations.gff"), str(tmp_path / "submission.gff")
    )
    add_interpro_descriptions.main(
        str(tmp_path / "entry.list"),
        str(tmp_path / "annotations.gff"),
        str(tmp_path / "with_descriptions.gff"),
    )

    parsed = dict()
    for name in ("annotations", "submission", "with_descriptions"):
        text = (tmp_path / f"{name}.gff").read_text()
        assert "\\" not in text, f"backslash escaping left in {name}.gff"
        parsed[name] = {
            standard_gff3_attributes(line.split("\t")[8])["ID"][
                0
            ]: standard_gff3_attributes(line.split("\t")[8])
            for line in text.splitlines()
            if not line.startswith("#")
        }
    return parsed


@pytest.mark.parametrize("name", ["annotations", "submission", "with_descriptions"])
def test_products_decode_to_the_original_names(outputs, name):
    products = {
        cds_id: attributes["product"] for cds_id, attributes in outputs[name].items()
    }
    assert products == {
        "P1": ["Phosphate permease, subunit A"],
        "P2": ["Acyl-CoA:ACP=transferase"],
        "P3": ["ATP synthase F0, A subunit"],
        "P4": ["hypothetical protein"],
        "P5": ["DNA-binding protein, HU family"],
    }


def test_eggnog_text_moved_to_note_decodes(outputs):
    assert outputs["annotations"]["P4"]["Note"] == [
        "eggNOG:This protein is involved in A=B; C & D transport"
    ]


def test_interpro_description_decodes(outputs):
    assert outputs["with_descriptions"]["P5"]["interpro"] == [
        "IPR000002: Two-component system; sensor & kinase [D]"
    ]
