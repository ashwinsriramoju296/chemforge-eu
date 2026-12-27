import unittest

from eudeploy.formula import molar_mass, parse_formula


class FormulaTest(unittest.TestCase):
    def test_glucose_molar_mass(self):
        self.assertAlmostEqual(molar_mass("C6H12O6"), 180.156, places=3)

    def test_water_molar_mass(self):
        self.assertAlmostEqual(molar_mass("H2O"), 18.015, places=3)

    def test_salt_molar_mass(self):
        self.assertAlmostEqual(molar_mass("NaCl"), 58.44, places=3)

    def test_parentheses_group(self):
        self.assertAlmostEqual(molar_mass("Ca(OH)2"), 74.092, places=3)

    def test_atom_counts(self):
        self.assertEqual(parse_formula("C6H12O6"), {"C": 6, "H": 12, "O": 6})
        self.assertEqual(parse_formula("Ca(OH)2"), {"Ca": 1, "O": 2, "H": 2})

    def test_invalid_formula_raises(self):
        with self.assertRaises(ValueError):
            parse_formula("C6(H2O")
        with self.assertRaises(ValueError):
            parse_formula("Xx2")


if __name__ == "__main__":
    unittest.main()
