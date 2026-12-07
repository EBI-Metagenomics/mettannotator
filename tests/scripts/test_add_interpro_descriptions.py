from bin.add_interpro_descriptions import add_ipr_descriptions
from bin.gff3_attributes import decode_value


def test_add_ipr_descriptions_encodes_each_description():
    ipr_types_and_descriptions = {
        "IPR000001": {"desc": "Two-component system; sensor & kinase", "type": "D"},
        "IPR000002": {
            "desc": "Phosphoglycerate mutase, 2,3-bisphosphoglycerate-dependent",
            "type": "F",
        },
    }
    result = add_ipr_descriptions(
        "IPR000001,IPR000002,IPR999999", ipr_types_and_descriptions
    )

    # descriptions are encoded; the commas between terms stay as multi-value separators
    assert result == (
        "IPR000001: Two-component system%3B sensor %26 kinase [D],"
        "IPR000002: Phosphoglycerate mutase%2C 2%2C3-bisphosphoglycerate-dependent [F],"
        "IPR999999"
    )
    assert [decode_value(term) for term in result.split(",")] == [
        "IPR000001: Two-component system; sensor & kinase [D]",
        "IPR000002: Phosphoglycerate mutase, 2,3-bisphosphoglycerate-dependent [F]",
        "IPR999999",
    ]
