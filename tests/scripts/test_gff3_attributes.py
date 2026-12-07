import pytest

from bin.gff3_attributes import (
    decode_value,
    encode_value,
    format_attributes,
    parse_attributes,
)


@pytest.mark.parametrize(
    "text, encoded",
    [
        ("ATP synthase F0, A subunit", "ATP synthase F0%2C A subunit"),
        ("A=B; C & D", "A%3DB%3B C %26 D"),
        ("50% identity", "50%25 identity"),
        ("tab\there", "tab%09here"),
        (
            "Toxin-antitoxin system, RelE/ParE family",
            "Toxin-antitoxin system%2C RelE/ParE family",
        ),
        ("Adenylate kinase", "Adenylate kinase"),
        ("", ""),
    ],
)
def test_encode_and_decode_round_trip(text, encoded):
    assert encode_value(text) == encoded
    assert decode_value(encoded) == text


def test_encode_percent_first_so_escapes_are_not_reencoded():
    # a literal "%2C" in the text must survive a round trip, not turn into a comma
    assert encode_value("100%2C") == "100%252C"
    assert decode_value(encode_value("100%2C")) == "100%2C"


def test_parse_keeps_values_encoded_and_multi_value_commas():
    attributes = parse_attributes(
        "ID=P1;product=ATP synthase F0%2C A subunit;Dbxref=GO:0005886,GO:0035435"
    )
    assert attributes == {
        "ID": "P1",
        "product": "ATP synthase F0%2C A subunit",
        "Dbxref": "GO:0005886,GO:0035435",
    }


def test_parse_skips_empty_items():
    assert parse_attributes("ID=P1;;locus_tag=P1;\n") == {"ID": "P1", "locus_tag": "P1"}


def test_parse_and_format_round_trip():
    col9 = "ID=P1;locus_tag=P1;product=A%3DB%3B C;Dbxref=GO:1,GO:2"
    assert format_attributes(parse_attributes(col9)) == col9
