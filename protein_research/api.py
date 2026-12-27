"""Build 6 (first half): the programmatic API.

The first four builds are functions a Python programmer imports.
This module is the API layer on top of them: small functions that
take plain values (a sequence as a string) and return plain
dictionaries. Dictionaries can be turned into JSON with one call
(json.dumps), which is exactly what the HTTP server in server.py
does - so anything that can use the API here can also be offered
over HTTP without new logic.

Error behaviour: these functions do not catch errors. If the
input is not valid, the library's own ValueError (with the
library's own message) is raised, so the caller sees the same
clear message the library would give directly.
"""

from .composition import composition_counts, composition_percentages, molecular_weight
from .translate import translate


def report(sequence):
    """Return a report on a protein sequence, as a dictionary.

    Keys:
        length                  number of amino acids
        molecular_weight        weight in daltons (Da)
        composition_percentages each amino acid's share, in percent
    """
    return {
        "length": len(sequence),
        "molecular_weight": molecular_weight(sequence),
        "composition_percentages": composition_percentages(sequence),
    }


def translate_dna(dna, to_stop=False):
    """Translate DNA into protein, as a dictionary.

    Keys:
        protein     the translated protein ("*" marks a stop
                    codon, unless to_stop is True)
    """
    return {"protein": translate(dna, to_stop=to_stop)}


def composition_of(sequence):
    """Return the composition of a protein sequence, as a dictionary.

    Keys:
        composition_counts      how many of each amino acid
        composition_percentages each amino acid's share, in percent
    """
    return {
        "composition_counts": composition_counts(sequence),
        "composition_percentages": composition_percentages(sequence),
    }
