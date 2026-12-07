from bin.annotate_gff import get_amr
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
