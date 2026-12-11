"""Make selected amides by reagent identifier, reusing loaded libraries."""
from pathlib import Path

from lillymol import MakeTheseMolecules, MolFromSmiles


def main():
    directory = Path(__file__).parent
    maker = MakeTheseMolecules(reactions=[directory / "amide.textproto"])
    assert maker.read_reagents([directory / "acids.smi", directory / "amines.smi"]) == [2, 2]
    product = maker.make(["acetic_acid", "ethylamine"], name_stem="batch")
    assert product is not None
    assert product.unique_smiles() == MolFromSmiles("CC(=O)NCC").unique_smiles()
    assert product.name() == "batch + acetic_acid + ethylamine"
    print(product.smiles(), product.name())
    # Repeated requests return independent molecules; products are not deduplicated.
    repeated = maker.make(["acetic_acid", "ethylamine"])
    assert repeated is not product
    assert repeated.name() == "acetic_acid + ethylamine"


if __name__ == "__main__":
    main()
