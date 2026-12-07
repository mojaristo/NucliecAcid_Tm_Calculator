"""Tools for checking and describing DNA and RNA sequences."""

from tmcalc.errors import InvalidSequenceError

DNA = "DNA"
RNA = "RNA"


def get_pairs(kind):
    """Returns a lookup table that says which letter pairs with which."""
    if kind == "DNA":
        return {"A": "T", "T": "A", "G": "C", "C": "G"}
    elif kind == "RNA":
        return {"A": "U", "U": "A", "G": "C", "C": "G"}
    else:
        raise ValueError("kind must be 'DNA' or 'RNA'")


def clean_sequence(text, kind="DNA"):
    """Cleans up a sequence the user typed and check that it is valid."""
    # Find out which letters are allowed (the keys of the pairs table)
    allowed = get_pairs(kind)

    # Make everything upper case and remove spaces, hyphens and new lines
    text = text.upper()
    text = text.replace(" ", "")
    text = text.replace("\t", "")
    text = text.replace("\n", "")
    text = text.replace("-", "")

    # Remove the 5' and 3' labels
    text = text.replace("5'", "")
    text = text.replace("3'", "")

    # Stop if nothing is left
    if text == "":
        raise InvalidSequenceError("The sequence is empty.")

    # Check every letter
    for letter in text:
        if letter not in allowed:
            raise InvalidSequenceError(
                f"'{letter}' is not a valid {kind} letter.")

    # A primer needs at least 2 letters to have a neighbor pair
    if len(text) < 2:
        raise InvalidSequenceError("The sequence needs at least 2 letters.")

    return text


def gc_content(seq):
    """Returns the percent of letters that are G or C (0 to 100)."""
    seq = seq.upper()
    if len(seq) == 0:
        raise InvalidSequenceError("The sequence is empty.")

    gc_count = 0
    for letter in seq:
        if letter == "G" or letter == "C":
            gc_count = gc_count + 1

    return 100 * gc_count / len(seq)


def complement(seq, kind="DNA"):
    """Returns the partner letter for every letter (A-T, G-C)."""
    pairs = get_pairs(kind)
    result = ""
    for letter in seq.upper():
        result = result + pairs[letter]
    return result


def reverse_complement(seq, kind="DNA"):
    """Returns the partner strand, read in its own 5' to 3' direction."""
    comp = complement(seq, kind)
    backwards = ""
    for letter in comp:
        backwards = letter + backwards
    return backwards


def is_self_complementary(seq, kind="DNA"):
    """Returns True if the sequence is the same as its reverse complement."""
    return seq.upper() == reverse_complement(seq, kind)
