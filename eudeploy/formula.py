"""Molecular formula parser and molar mass for chemforge-eu (BSD-3-Clause upstream: rdkit/rdkit)."""

MASSES = {
    "H": 1.008,
    "C": 12.011,
    "N": 14.007,
    "O": 15.999,
    "Na": 22.990,
    "Mg": 24.305,
    "P": 30.974,
    "S": 32.06,
    "Cl": 35.45,
    "K": 39.098,
    "Ca": 40.078,
    "Fe": 55.845,
}


def _parse(text, i, stop_at_paren):
    counts = {}
    n = len(text)
    while i < n:
        ch = text[i]
        if ch == "(":
            sub, i = _parse(text, i + 1, True)
            i += 1
            j = i
            while j < n and text[j].isdigit():
                j += 1
            mult = int(text[i:j]) if j > i else 1
            i = j
            for symbol, count in sub.items():
                counts[symbol] = counts.get(symbol, 0) + count * mult
        elif ch == ")":
            if not stop_at_paren:
                raise ValueError("unbalanced ')'")
            return counts, i
        elif ch.isupper():
            j = i + 1
            while j < n and text[j].islower():
                j += 1
            symbol = text[i:j]
            if symbol not in MASSES:
                raise ValueError("unknown element: " + symbol)
            k = j
            while k < n and text[k].isdigit():
                k += 1
            mult = int(text[j:k]) if k > j else 1
            if mult <= 0:
                raise ValueError("element count must be positive")
            counts[symbol] = counts.get(symbol, 0) + mult
            i = k
        else:
            raise ValueError("unexpected character: " + ch)
    if stop_at_paren:
        raise ValueError("unbalanced '('")
    return counts, i


def parse_formula(formula):
    """Return an atom-count dict for a chemical formula such as C6H12O6."""
    if not isinstance(formula, str) or not formula.strip():
        raise ValueError("formula must be a non-empty string")
    counts, _ = _parse(formula.strip(), 0, False)
    if not counts:
        raise ValueError("formula has no atoms")
    return counts


def molar_mass(formula):
    """Return molar mass in g/mol, rounded to 3 decimals."""
    counts = parse_formula(formula)
    return round(sum(MASSES[symbol] * count for symbol, count in counts.items()), 3)
