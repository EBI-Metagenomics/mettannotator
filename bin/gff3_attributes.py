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
#

"""
Reading and writing GFF3 column 9 (attributes), shared by all mettannotator scripts.

Attribute values use GFF3 percent-encoding: characters with a special meaning in column 9 are
written as %XX (e.g. "ATP synthase F0, A subunit" -> "ATP synthase F0%2C A subunit"). An
unencoded comma separates the values of a multi-value attribute (e.g. Dbxref=GO:0005886,GO:0035435).

Values are kept encoded while a GFF is processed: parse_attributes does not decode them, so they
can be written back unchanged and multi-value commas are not lost. Use encode_value on free text
(a product name, a description) before putting it into column 9, and decode_value to get the
plain text back.
"""

from urllib.parse import unquote

# "%" must be encoded first, so that the escapes added for the other characters are not re-encoded
_ENCODINGS = {
    "%": "%25",
    ";": "%3B",
    "=": "%3D",
    "&": "%26",
    ",": "%2C",
    "\t": "%09",
    "\n": "%0A",
    "\r": "%0D",
}


def encode_value(text):
    """Encode free text as a single GFF3 attribute value."""
    for character, encoded in _ENCODINGS.items():
        text = text.replace(character, encoded)
    return text


def decode_value(value):
    """Decode a GFF3 attribute value back to plain text."""
    return unquote(value)


def parse_attributes(col9):
    """
    Split column 9 into {key: value}, keeping the values encoded. Empty items, e.g. from a
    trailing semicolon, are skipped.
    """
    return dict(item.split("=", 1) for item in col9.strip().split(";") if item)


def format_attributes(attributes):
    """Join {key: value} (values already encoded) back into column 9."""
    return ";".join(f"{key}={value}" for key, value in attributes.items())
