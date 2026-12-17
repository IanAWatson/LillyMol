import os
import subprocess
import sys
import tempfile
import unittest

sys.path.insert(0, os.path.dirname(__file__))


def _runfile_path(path):
    runfiles_dir = os.environ.get("RUNFILES_DIR")
    if runfiles_dir:
        candidate = os.path.join(runfiles_dir, "_main", path)
        if os.path.exists(candidate):
            return candidate

    candidate = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", path))
    if os.path.exists(candidate):
        return candidate

    candidate = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "bazel-bin", path))
    if os.path.exists(candidate):
        return candidate

    return None

import lillymol
import lillymol_bdb


class TestNanobindBdb(unittest.TestCase):

    def test_ring_database(self):
        tool = _runfile_path("Molecule_Tools_Bdb/smi2rings_bdb")
        self.assertIsNotNone(tool)
        with tempfile.TemporaryDirectory() as tmpdir:
            def build(name, smiles):
                source = os.path.join(tmpdir, name + ".smi")
                database = os.path.join(tmpdir, name + ".bdb")
                with open(source, "w", encoding="utf-8") as writer:
                    for i, smi in enumerate(smiles):
                        writer.write(f"{smi} mol{i}\n")
                subprocess.run([tool, "-d", database, "-d", "STORE", "-j", "ring",
                                "-n", source], check=True, capture_output=True)
                return database

            first = build("first", ["c1ccccc1"] * 2 + ["C1CCCCC1"] * 3)
            second = build("second", ["c1ccccc1"] * 4)
            benzene = lillymol.MolFromSmiles("c1ccccc1 benzene")
            mixed = lillymol.MolFromSmiles("c1ccccc1.C1CCCCC1 mixed")
            unseen = lillymol.MolFromSmiles("C1CCCC1 unseen")
            acyclic = lillymol.MolFromSmiles("CCO ethanol")
            original = (mixed.unique_smiles(), mixed.name())
            with lillymol_bdb.RingDatabase(first, bare_ring_fallback=True) as db:
                self.assertEqual(db.rarest_ring_count(benzene), 2)
                self.assertEqual(db.rarest_ring_count(mixed), 2)
                self.assertEqual(db.rarest_ring_count(unseen), 0)
                self.assertIsNone(db.rarest_ring_count(acyclic))
                self.assertEqual((mixed.unique_smiles(), mixed.name()), original)
                self.assertEqual(db.rarest_ring_count(
                    lillymol.MolFromSmiles("c1ccccc1.C1CCCC1")), 0)
            db.close()
            with self.assertRaises(RuntimeError):
                db.rarest_ring_count(benzene)
            with lillymol_bdb.RingDatabase([first, second], bare_ring_fallback=True) as db:
                self.assertEqual(db.rarest_ring_count(benzene), 4)
                self.assertEqual(db.rarest_ring_count(mixed), 3)
            with lillymol_bdb.RingDatabase(first, max_ring_size=5) as db:
                self.assertIsNone(db.rarest_ring_count(benzene))
            toluene = lillymol.MolFromSmiles("Cc1ccccc1 toluene")
            with lillymol_bdb.RingDatabase(first) as db:
                self.assertEqual(db.rarest_ring_count(toluene), 0)
            with lillymol_bdb.RingDatabase(first, bare_ring_fallback=True) as db:
                self.assertEqual(db.rarest_ring_count(toluene), 2)
            corrupt_input = os.path.join(tmpdir, "corrupt.txt")
            corrupt_db = os.path.join(tmpdir, "corrupt.bdb")
            with open(corrupt_input, "w", encoding="utf-8") as writer:
                writer.write(f"{benzene.unique_smiles()} not_a_ring_proto\n")
            subprocess.run([_runfile_path("BerkeleyDB/iwbdb_load"), "-d", corrupt_db,
                            corrupt_input], check=True, capture_output=True)
            with lillymol_bdb.RingDatabase(corrupt_db) as db:
                with self.assertRaises(RuntimeError):
                    db.rarest_ring_count(benzene)
            labelled = lillymol.MolFromSmiles("[13CH2]1CCCCC1 labelled")
            before = labelled.unique_smiles()
            with lillymol_bdb.RingDatabase(
                    first, remove_isotopes=True, attachment_labels=False,
                    bare_ring_fallback=True, standardize=True) as db:
                self.assertEqual(db.rarest_ring_count(labelled), 3)
                self.assertEqual(labelled.unique_smiles(), before)
            with lillymol_bdb.RingDatabase(first, standardize=["all"]) as db:
                self.assertIsNone(db.rarest_ring_count(acyclic))
            with self.assertRaises(ValueError):
                lillymol_bdb.RingDatabase(first, max_ring_size=2)
            with self.assertRaises(ValueError):
                lillymol_bdb.RingDatabase(first, attachment_labels=False)
            with self.assertRaises(ValueError):
                lillymol_bdb.RingDatabase([])
            with self.assertRaises(RuntimeError):
                lillymol_bdb.RingDatabase(os.path.join(tmpdir, "missing.bdb"))

    def test_collection_and_variable_expansion(self):
        tool = _runfile_path("Molecule_Tools_Bdb/smi2rings_bdb")
        self.assertIsNotNone(tool)
        names = ("LILLYMOL_COLLECTIONS_DIR", "RINGDB_TEST_DIR")
        saved = {name: os.environ.get(name) for name in names}

        def restore():
            for name, value in saved.items():
                if value is None:
                    os.environ.pop(name, None)
                else:
                    os.environ[name] = value

        def build(database, smiles, *labels):
            source = database + ".smi"
            with open(source, "w", encoding="utf-8") as writer:
                for i, smi in enumerate(smiles):
                    writer.write(f"{smi} mol{i}\n")
            subprocess.run([tool, "-d", database, "-d", "STORE", *labels, "-n", source],
                           check=True, capture_output=True)
            return database

        try:
            with tempfile.TemporaryDirectory() as tmpdir:
                collections = os.path.join(tmpdir, "collections")
                os.makedirs(os.path.join(collections, "testcoll"))
                build(os.path.join(collections, "testcoll", "testcoll.rings.bdb"),
                      ["c1ccccc1"] * 2, "-j", "ring")
                # Built with every form, as Makefile.collection does, from toluene
                # only. Ethylbenzene shares the attachment-labelled key but not the
                # environment key.
                environment = build(os.path.join(tmpdir, "environment.bdb"),
                                    ["Cc1ccccc1"], "-j", "ring", "-j", "iso",
                                    "-j", "env", "-j", "env=UST:achry")
                benzene = lillymol.MolFromSmiles("c1ccccc1 benzene")
                ethylbenzene = lillymol.MolFromSmiles("CCc1ccccc1 ethylbenzene")

                os.environ["LILLYMOL_COLLECTIONS_DIR"] = collections
                with lillymol_bdb.RingDatabase("COLLECTION:testcoll",
                                               bare_ring_fallback=True) as db:
                    self.assertEqual(db.rarest_ring_count(benzene), 2)
                for bad in ["COLLECTION:", "COLLECTION:missing", "COLLECTION:../testcoll",
                            "COLLECTION:test/coll", "COLLECTION:9coll"]:
                    with self.subTest(spec=bad):
                        with self.assertRaises(ValueError):
                            lillymol_bdb.RingDatabase(bad, bare_ring_fallback=True)
                del os.environ["LILLYMOL_COLLECTIONS_DIR"]
                with self.assertRaises(ValueError):
                    lillymol_bdb.RingDatabase("COLLECTION:testcoll", bare_ring_fallback=True)

                # ${VAR} is expanded in a path. $VAR is not.
                os.environ["RINGDB_TEST_DIR"] = collections
                with lillymol_bdb.RingDatabase("${RINGDB_TEST_DIR}/testcoll/testcoll.rings.bdb",
                                               bare_ring_fallback=True) as db:
                    self.assertEqual(db.rarest_ring_count(benzene), 2)
                with self.assertRaises(RuntimeError):
                    lillymol_bdb.RingDatabase("$RINGDB_TEST_DIR/testcoll/testcoll.rings.bdb",
                                              bare_ring_fallback=True)
                with self.assertRaises(ValueError):
                    lillymol_bdb.RingDatabase("${RINGDB_NOT_SET_FOR_TEST}/x.bdb",
                                              bare_ring_fallback=True)

                # atom_typing turns attachment labels off unless they are asked for.
                with lillymol_bdb.RingDatabase(environment, atom_typing="UST:achry") as db:
                    self.assertEqual(db.rarest_ring_count(ethylbenzene), 0)
                with lillymol_bdb.RingDatabase(environment, atom_typing="UST:achry",
                                               attachment_labels=True) as db:
                    self.assertGreater(db.rarest_ring_count(ethylbenzene), 0)
        finally:
            restore()

    def test_import_and_construct(self):
        self.assertIsNotNone(lillymol_bdb.Selimsteg())
        precedent = lillymol_bdb.SyntheticPrecedentDatabases()
        self.assertIn("Synthetic Precedent database", repr(precedent))
        self.assertTrue(precedent.set_max_radius(2))
        precedent.close()

    def test_open_missing_database_fails(self):
        lookup = lillymol_bdb.Selimsteg()
        self.assertFalse(lookup.open_database("/no/such/berkeleydb/file.bdb"))
        lookup.close()

    def test_selimsteg_lookup(self):
        loader = _runfile_path("BerkeleyDB/iwbdb_load")
        if loader is None:
            self.skipTest("iwbdb_load not available in runfiles")

        with tempfile.TemporaryDirectory() as tmpdir:
            input_fname = os.path.join(tmpdir, "id_smiles.txt")
            dbname = os.path.join(tmpdir, "id_smiles.bdb")
            with open(input_fname, "w", encoding="utf-8") as writer:
                writer.write("mol1 CCO\n")
                writer.write("mol2 c1ccccc1\n")

            subprocess.run([loader, "-d", dbname, input_fname], check=True)

            # In a with block so the database is closed before the temporary
            # directory goes away. Leaving it open passes on a local filesystem,
            # where unlinking an open file works, but on NFS the unlink becomes a
            # silly rename to .nfsXXXX and cleanup fails with ENOTEMPTY. The bazel
            # sandbox puts /tmp on NFS here.
            with lillymol_bdb.Selimsteg() as lookup:
                self.assertTrue(lookup.open_database(dbname))
                self.assertEqual(lookup.get_smiles("mol1"), "CCO")
                self.assertIsNone(lookup.get_smiles("missing"))

                mol = lookup.get_molecule("mol2")
                self.assertIsNotNone(mol)
                self.assertEqual(mol.unique_smiles(), "c1ccccc1")
                self.assertEqual(mol.name(), "mol2")

                mols = lookup.get_molecules(["mol1", "missing", "mol2"])
                self.assertEqual(len(mols), 3)
                self.assertEqual(mols[0].unique_smiles(), "OCC")
                self.assertEqual(mols[1].natoms(), 0)
                self.assertEqual(mols[2].unique_smiles(), "c1ccccc1")

                lookup.close()

    def test_structure_database_lookup(self):
        loader = _runfile_path("Molecule_Tools_Bdb/structure_database_load")
        if loader is None:
            self.skipTest("structure_database_load not available in runfiles")

        with tempfile.TemporaryDirectory() as tmpdir:
            input_fname = os.path.join(tmpdir, "molecules.smi")
            dbstem = os.path.join(tmpdir, "structures")
            with open(input_fname, "w", encoding="utf-8") as writer:
                writer.write("CCO ethanol\n")
                writer.write("C1CCCCC1 cyclohexane\n")

            subprocess.run([loader, "-d", dbstem, input_fname], check=True)

            db = lillymol_bdb.StructureDatabase()
            self.assertTrue(db.open_read(dbstem))
            self.assertEqual(lillymol_bdb.value(lillymol_bdb.LookupParams.EXACT), 1)
            self.assertEqual(lillymol_bdb.value(lillymol_bdb.LookupParams.GRAPH), 8)

            ethanol = lillymol.MolFromSmiles("CCO query")
            self.assertEqual(db.lookup(ethanol), "ethanol")

            propanol = lillymol.MolFromSmiles("CCCO propanol")
            self.assertIsNone(db.lookup(propanol))

            strip_mask = lillymol_bdb.value(lillymol_bdb.LookupParams.STRIP)
            mixture = lillymol.MolFromSmiles("CCO.O mixture")
            self.assertEqual(db.lookup(mixture, strip_mask), "ethanol")

            graph_mask = lillymol_bdb.value(lillymol_bdb.LookupParams.GRAPH)
            self.assertEqual(db.lookup(ethanol, graph_mask), "ethanol")

            db.close()

    def test_substituent_identification_lookup(self):
        tool = _runfile_path("Molecule_Tools_Bdb/substituent_identification")
        if tool is None:
            self.skipTest("substituent_identification not available in runfiles")

        with tempfile.TemporaryDirectory() as tmpdir:
            input_fname = os.path.join(tmpdir, "build.smi")
            dbname = os.path.join(tmpdir, "substituents.bdb")
            with open(input_fname, "w", encoding="utf-8") as writer:
                writer.write("CC ethane\n")
                writer.write("CO methanol\n")
                writer.write("CN methylamine\n")

            subprocess.run(
                [tool, "-d", dbname, "-B", "-R", "2", "-w", "1", "-M", "2", input_fname],
                check=True,
            )

            with lillymol_bdb.SubstituentIdentificationLookup() as lookup:
                self.assertTrue(lookup.open_database(dbname))
                lookup.set_default_new_molecule_starting_points(1)
                lookup.set_max_substituent_size(2)

                mol = lillymol.MolFromSmiles("C methane")
                replacements = lookup.generate_replacements(mol)

                self.assertEqual(len(replacements), 3)
                self.assertEqual(
                    sorted(replacement.donor for replacement in replacements),
                    ["ethane", "methanol", "methylamine"],
                )
                for replacement in replacements:
                    self.assertEqual(replacement.name, "methane")
                    self.assertEqual(replacement.radius, 1)
                    self.assertGreaterEqual(replacement.examples, 1)
                    self.assertTrue(replacement.smiles)
                    self.assertEqual(replacement.molecule.name(), "methane")
                lookup.close()

            for limit, expected in ((0, 0), (1, 0), (2, 3)):
                with self.subTest(formula_limit=limit):
                    with lillymol_bdb.SubstituentIdentificationLookup() as lookup:
                        self.assertTrue(lookup.open_database(dbname))
                        lookup.set_default_new_molecule_starting_points(1)
                        lookup.set_max_substituent_size(2)
                        lookup.set_max_formula_difference(limit)
                        self.assertEqual(len(lookup.generate_replacements(mol)), expected)

            target = os.path.join(tmpdir, "target.smi")
            with open(target, "w", encoding="utf-8") as writer:
                writer.write("C query\n")
            for limit, expected in (("0", 0), ("1", 0), ("2", 1)):
                result = subprocess.run(
                    [tool, "-d", dbname, "-y", "-M", "2", "-Y", "maxgen=1",
                     "-Y", "maxfdiff=" + limit, target],
                    capture_output=True, text=True, check=True)
                self.assertEqual(len(result.stdout.splitlines()), expected)
            for invalid in ("-1", "1.5", "4294967296", ""):
                result = subprocess.run(
                    [tool, "-d", dbname, "-y", "-Y", "maxfdiff=" + invalid, target],
                    capture_output=True, text=True)
                self.assertNotEqual(result.returncode, 0)
                self.assertIn("nonnegative whole number", result.stderr)

    def test_substituent_context_smarts(self):
        tool = _runfile_path("Molecule_Tools_Bdb/substituent_identification")
        self.assertIsNotNone(tool)
        with tempfile.TemporaryDirectory() as tmpdir:
            source = os.path.join(tmpdir, "build.smi")
            target = os.path.join(tmpdir, "query.smi")
            database = os.path.join(tmpdir, "subs.bdb")
            context = os.path.join(tmpdir, "context.bdb")
            with open(source, "w", encoding="utf-8") as writer:
                writer.write("CCC propane\nCCO ethanol\nCCN ethylamine\n")
            with open(target, "w", encoding="utf-8") as writer:
                writer.write("CC ethane\n")
            subprocess.run([tool, "-B", "-d", database, "-R", "2", "-w", "1",
                            "-M", "2", "-Y", "bit2smt=" + context, source], check=True)
            with open(context, "rb") as reader:
                database_before = reader.read()
            with lillymol_bdb.SubstituentIdentificationLookup() as lookup:
                self.assertTrue(lookup.open_database(database))
                self.assertTrue(lookup.open_context_smarts_database(context))
                lookup.set_default_new_molecule_starting_points(1)
                lookup.set_min_shell_radius(1)
                lookup.set_max_substituent_size(2)
                for remove_isotopes in (False, True):
                    lookup.set_remove_isotopes_from_product(remove_isotopes)
                    results = lookup.generate_replacements(lillymol.MolFromSmiles("CC ethane"))
                    self.assertGreaterEqual(len(results), 3)
                    for result in results:
                        self.assertTrue(result.context_smarts)
                        query = lillymol.SubstructureQuery()
                        self.assertTrue(query.build_from_smarts(result.context_smarts))
                        self.assertGreater(query.substructure_search(result.molecule), 0)
            command = [tool, "-d", database, "-s", "C", "-r", "1", "-M", "2"]
            plain = subprocess.run([*command, target], text=True, capture_output=True, check=True).stdout
            self.assertNotIn("CONTEXT=", plain)
            annotated = subprocess.run([*command, "-Y", "bit2smt=" + context, target],
                                       text=True, capture_output=True, check=True).stdout
            self.assertIn(" CONTEXT=", annotated)
            self.assertEqual(len(plain.splitlines()), len(annotated.splitlines()))
            proto = subprocess.run([*command, "-Y", "bit2smt=" + context,
                                    "-Y", "textproto", "-Y", "write_frag", target],
                                   text=True, capture_output=True, check=True).stdout
            self.assertIn('context_smarts: "', proto)
            self.assertIn('frag: "', proto)
            # Valid database with no matching binary bit keys: annotations are optional.
            unrelated = os.path.join(tmpdir, "unrelated.bdb")
            text = os.path.join(tmpdir, "unrelated.txt")
            with open(text, "w", encoding="utf-8") as writer:
                writer.write("unrelated value\n")
            subprocess.run([_runfile_path("BerkeleyDB/iwbdb_load"), "-d", unrelated, text], check=True)
            missing = subprocess.run([*command, "-Y", "bit2smt=" + unrelated, target],
                                     text=True, capture_output=True, check=True).stdout
            self.assertEqual(missing, plain)
            failure = subprocess.run([*command, "-Y", "bit2smt=" + os.path.join(tmpdir, "missing.bdb"), target],
                                     text=True, capture_output=True)
            self.assertNotEqual(failure.returncode, 0)
            self.assertFalse(os.path.exists(os.path.join(tmpdir, "missing.bdb")))
            with open(context, "rb") as reader:
                self.assertEqual(reader.read(), database_before)

    def test_substituent_identification_query_driven_replacement(self):
        tool = _runfile_path("Molecule_Tools_Bdb/substituent_identification")
        if tool is None:
            self.skipTest("substituent_identification not available in runfiles")

        with tempfile.TemporaryDirectory() as tmpdir:
            input_fname = os.path.join(tmpdir, "phenyl_substituents.smi")
            dbname = os.path.join(tmpdir, "phenyl_substituents.bdb")
            with open(input_fname, "w", encoding="utf-8") as writer:
                writer.write("Clc1ccccc1 chloro\n")
                writer.write("Nc1ccccc1 nitrogen\n")
                writer.write("Oc1ccccc1 oxygen\n")
                writer.write("Sc1ccccc1 sulphur\n")

            subprocess.run(
                [tool, "-d", dbname, "-B", "-R", "4", "-Y", "dbproto", input_fname],
                check=True,
            )

            with lillymol_bdb.SubstituentIdentificationLookup() as lookup:
                self.assertTrue(lookup.open_database(dbname))
                self.assertTrue(lookup.add_query_from_smarts("[r]-!@*"))
                lookup.set_break_molecule_at_first_two_matched_atoms(True)

                phenol = lillymol.MolFromSmiles("Oc1ccccc1 phenol")
                replacements = lookup.generate_replacements(phenol)

                self.assertEqual(
                    sorted(replacement.smiles for replacement in replacements),
                    [
                        "[1C]1(=CC=CC=C1)[1Cl]",
                        "[1C]1(=CC=CC=C1)[1NH2]",
                        "[1C]1(=CC=CC=C1)[1SH]",
                    ],
                )
                self.assertEqual(
                    sorted(replacement.donor for replacement in replacements),
                    ["chloro", "nitrogen", "sulphur"],
                )
                lookup.close()

            with lillymol_bdb.SubstituentIdentificationLookup() as lookup:
                self.assertTrue(lookup.open_database(dbname))
                self.assertTrue(lookup.add_query_from_smarts("[r]-!@*"))
                lookup.set_break_molecule_at_first_two_matched_atoms(True)
                lookup.set_max_matches_per_input_molecule(2)

                phenol = lillymol.MolFromSmiles("Oc1ccccc1 phenol")
                replacements = lookup.generate_replacements(phenol)

                self.assertEqual(len(replacements), 2)
                lookup.close()

            with lillymol_bdb.SubstituentIdentificationLookup() as lookup:
                self.assertTrue(lookup.open_database(dbname))
                self.assertTrue(lookup.add_query_from_smarts("[r]-!@*"))
                lookup.set_break_molecule_at_first_two_matched_atoms(True)
                lookup.set_remove_isotopes_from_product(True)

                phenol = lillymol.MolFromSmiles("Oc1ccccc1 phenol")
                replacements = lookup.generate_replacements(phenol)

                self.assertEqual(
                    sorted(replacement.smiles for replacement in replacements),
                    [
                        "C1(=CC=CC=C1)Cl",
                        "C1(=CC=CC=C1)N",
                        "C1(=CC=CC=C1)S",
                    ],
                )
                lookup.close()

    def test_selimsteg_with_no_database_open(self):
        """Used to dereference a null Db* and take the process down."""
        lookup = lillymol_bdb.Selimsteg()
        self.assertIsNone(lookup.get_smiles("anything"))
        self.assertIsNone(lookup.get_molecule("anything"))
        self.assertEqual(lookup.get_molecules(["a", "b"])[0].natoms(), 0)
        lookup.close()          # idempotent, and safe with nothing open
        lookup.close()



if __name__ == "__main__":
    unittest.main()
