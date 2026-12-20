"""Regression tests for accuracy bugs found during the line-by-line review.

Run with no extra dependencies (stdlib unittest only)::

    PYTHONPATH=python python -m unittest discover -s tests -v

Every test here pins a bug that was actually found and fixed. If one fails,
that bug has come back.
"""

from __future__ import annotations

import tempfile
import threading
import time
import unittest
from pathlib import Path
from unittest import mock

import biopredict
from biopredict import cache, cli, descriptors, m0_input, m1_functional, m4_kg, stages


class UnitDetectionTests(unittest.TestCase):
    """A temperature in a value string may be a condition, not the unit."""

    def test_solubility_temperature_is_condition(self):
        unit = m1_functional._unit_from_text(
            "less than 1 mg/mL at 73 °F (NTP, 1992)", "", temperature_is_value=False)
        self.assertEqual(unit, "mg/mL")

    def test_boiling_point_temperature_is_value(self):
        unit = m1_functional._unit_from_text(
            "136 °C at 760 mmHg", "°C", temperature_is_value=True)
        self.assertEqual(unit, "°C")
        self.assertEqual(
            m1_functional._unit_from_text("275 °F (NTP, 1992)", "°C",
                                          temperature_is_value=True), "°F")

    def test_vapor_pressure_and_density(self):
        self.assertEqual(
            m1_functional._unit_from_text("0 mmHg (approx)", "",
                                          temperature_is_value=False), "mmHg")
        self.assertEqual(
            m1_functional._unit_from_text("1.4 - Denser than water", "g/cm³",
                                          temperature_is_value=False), "g/cm³")


class ResponseSizeCapTests(unittest.TestCase):
    """A runaway HTTP body must fail the request, not exhaust memory."""

    def test_net_open_rejects_oversized_body(self):
        from biopredict import net as net_mod

        class FakeResp:
            def __enter__(self):
                return self

            def __exit__(self, *a):
                return False

            def read(self, n=-1):
                self.requested = n
                return b"x" * (n if n and n > 0 else 10)

        fake = FakeResp()
        with mock.patch("urllib.request.urlopen", return_value=fake):
            with self.assertRaises(OSError):
                net_mod._open("https://example.invalid/big")
        # must ask for at most cap+1 bytes, never an unbounded read
        self.assertEqual(fake.requested, net_mod.MAX_RESPONSE_BYTES + 1)

    def test_cache_raw_open_rejects_oversized_body(self):
        from biopredict import cache as cache_mod

        class FakeResp:
            def __enter__(self):
                return self

            def __exit__(self, *a):
                return False

            def read(self, n=-1):
                self.requested = n
                return b"x" * (n if n and n > 0 else 10)

        fake = FakeResp()
        with mock.patch("urllib.request.urlopen", return_value=fake):
            with self.assertRaises(OSError):
                cache_mod._raw_open("https://example.invalid/big")
        self.assertEqual(fake.requested, cache_mod.MAX_RESPONSE_BYTES + 1)


class RegistryIdTests(unittest.TestCase):
    """CAS/registry numbers must not be mistaken for English drug names."""

    def test_registry_ids_filtered(self):
        for text in ("CAS 50-78-2", "50-78-2", "UNII:R16CO5Y76E",
                     "CHEBI:15365", "EC 50"):
            with self.subTest(text=text):
                self.assertTrue(m1_functional._looks_like_registry_id(text))

    def test_real_names_kept(self):
        for text in ("Aspirin", "Acetylsalicylic acid", "Ibuprofen",
                     "Vitamin C", "IBMX", "2-Acetoxybenzoic acid"):
            with self.subTest(text=text):
                self.assertFalse(m1_functional._looks_like_registry_id(text))

    def test_english_name_skips_cas_synonym(self):
        record = {"name": "阿司匹林", "query": "阿司匹林",
                  "synonyms": ["CAS 50-78-2", "Aspirin"]}
        self.assertEqual(m1_functional.english_name_for(record), "Aspirin")


class DruglikenessRuleTests(unittest.TestCase):
    """All five druglikeness filters must use their published definitions."""

    @classmethod
    def setUpClass(cls):
        from rdkit import Chem
        cls.aspirin = Chem.MolFromSmiles("CC(=O)Oc1ccccc1C(=O)O")
        cls.ibuprofen = Chem.MolFromSmiles("CC(C)CC1=CC=C(C=C1)C(C)C(=O)O")
        cls.ethanol = Chem.MolFromSmiles("CCO")

    def evaluate(self, mol):
        p = descriptors.physchem(mol)
        return descriptors.druglikeness(mol, p), p

    def test_ghose_has_four_canonical_criteria(self):
        dl, _ = self.evaluate(self.aspirin)
        ghose = dl["ghose"]
        self.assertEqual(ghose["total"], 4)
        criteria = " ".join(ghose["criteria"])
        self.assertIn("折射率", criteria)
        self.assertIn("总原子数", criteria)
        self.assertTrue(ghose["pass"])  # aspirin: MW 180, MR 44.7, 21 atoms

    def test_muegge_has_nine_criteria(self):
        dl, _ = self.evaluate(self.ibuprofen)
        self.assertEqual(dl["muegge"]["total"], 9)
        self.assertTrue(dl["muegge"]["pass"])

    def test_lipinski_uses_original_no_count(self):
        dl, p = self.evaluate(self.aspirin)
        self.assertIn("hbd_lipinski", p)
        self.assertIn("hba_lipinski", p)
        self.assertEqual(p["hba_lipinski"], 4.0)  # N+O, not NumHAcceptors=3
        criteria = " ".join(dl["lipinski"]["criteria"])
        self.assertIn("Lipinski 口径", criteria)

    def test_m1_publishes_lipinski_descriptors(self):
        """M1's physchem assembly must surface the Lipinski-count fields.

        A previous fix added them to descriptors.physchem() but the M1 stage
        only iterated a fixed key list, so a fresh pipeline run emitted None.
        Network calls are mocked: this tests the assembly logic, not the APIs.
        """
        from biopredict.m1_functional import run as m1_run
        with mock.patch.object(m1_functional, "measured_properties", return_value={}), \
             mock.patch.object(m1_functional, "get_json", return_value=None), \
             mock.patch.object(m1_functional, "chebi_lookup",
                               return_value={"chebi_ids": [], "chebi_label": "",
                                             "chebi_url": "", "parents": [],
                                             "parent_terms": [], "roles": [],
                                             "source_url": "", "warning": ""}), \
             mock.patch.object(m1_functional, "classyfire_lookup",
                               return_value={"data": None, "url": "", "warning": ""}), \
             mock.patch.object(m1_functional, "mesh_lookup",
                               return_value={"terms": [], "tree_numbers": [],
                                             "descriptors": [], "url": "", "warning": ""}), \
             mock.patch.object(m1_functional, "atc_lookup", return_value=[]):
            step = m1_run({"name": "aspirin", "cid": 2244,
                           "smiles": "CC(=O)Oc1ccccc1C(O)=O",
                           "isomeric_smiles": "CC(=O)Oc1ccccc1C(O)=O"},
                          {"run_dir": Path(tempfile.gettempdir()), "run": None})
        phys = (step.data or {}).get("physchem") or {}
        for key in ("hbd_lipinski", "hba_lipinski"):
            self.assertIsInstance(phys.get(key), dict, f"{key} missing from M1 output")
            self.assertIsNotNone(phys[key].get("value"))

    def test_veber_has_hbd_hba_alternative(self):
        dl, _ = self.evaluate(self.aspirin)
        criteria = " ".join(dl["veber"]["criteria"])
        self.assertIn("HBD+HBA", criteria)

    def test_physchem_five_tuple_fields(self):
        _, p = self.evaluate(self.aspirin)
        for key, value in p.items():
            if isinstance(value, dict):
                for field in ("value", "unit", "basis", "method", "source_url"):
                    self.assertIn(field, value, f"{key} missing {field}")


class CacheTests(unittest.TestCase):
    """Caching is a performance layer, never a correctness layer."""

    def test_failure_not_cached(self):
        with tempfile.TemporaryDirectory() as d:
            c = cache.HTTPCache(Path(d))
            calls = []

            def failing():
                calls.append(1)
                return None

            self.assertIsNone(c.get_or_fetch("https://x/fail", failing))
            self.assertIsNone(c.get_or_fetch("https://x/fail", failing))
            self.assertEqual(len(calls), 2)  # a miss must stay a miss

    def test_concurrent_dedup_success(self):
        with tempfile.TemporaryDirectory() as d:
            c = cache.HTTPCache(Path(d))
            calls = []

            def slow():
                calls.append(1)
                time.sleep(0.2)
                return {"ok": 1}

            results = []
            threads = [threading.Thread(
                target=lambda: results.append(c.get_or_fetch("https://x/s", slow)))
                for _ in range(3)]
            for t in threads:
                t.start()
            for t in threads:
                t.join()
            self.assertEqual(len(calls), 1)
            self.assertEqual(results, [{"ok": 1}] * 3)

    def test_concurrent_dedup_failure(self):
        with tempfile.TemporaryDirectory() as d:
            c = cache.HTTPCache(Path(d))
            calls = []

            def failing():
                calls.append(1)
                time.sleep(0.2)
                return None

            results = []
            threads = [threading.Thread(
                target=lambda: results.append(c.get_or_fetch("https://x/f", failing)))
                for _ in range(2)]
            for t in threads:
                t.start()
            for t in threads:
                t.join()
            self.assertEqual(len(calls), 1)
            self.assertEqual(results, [None, None])

    def test_cache_dir_is_portable(self):
        source = Path(cache.__file__).read_text(encoding="utf-8")
        self.assertNotIn("D:/github/Biopredict", source)
        self.assertNotIn("D:\\github", source)

    def test_cached_get_text_failure_is_none_not_empty_string(self):
        from biopredict import cache as cache_mod
        with mock.patch.object(cache_mod, "_raw_get_text", return_value=None):
            self.assertIsNone(cache_mod.cached_get_text(
                "https://example.test/x", use_cache=False))
            cache_mod.set_cache_enabled(False)
            try:
                self.assertIsNone(cache_mod.cached_get_text("https://example.test/x"))
            finally:
                cache_mod.set_cache_enabled(True)

    def test_runtime_disable_switch(self):
        cache.set_cache_enabled(False)
        try:
            self.assertFalse(cache.cache_enabled())
        finally:
            cache.set_cache_enabled(True)


class RateLimitTests(unittest.TestCase):
    def test_zero_rate_does_not_divide_by_zero(self):
        bucket = stages_module_bucket()
        self.assertFalse(bucket.take(1, block=True, timeout=0.05))

    def test_chebi_backend_recognized(self):
        from biopredict.ratelimit import get_api_key
        key = get_api_key("https://www.ebi.ac.uk/chebi/backend/api/public/x")
        self.assertEqual(key, "ebi_ols")

    def test_protected_request_uses_valid_kwarg(self):
        from biopredict.ratelimit import protected_request
        self.assertEqual(
            protected_request(lambda: 42,
                              "https://api.fda.gov/drug/event.json"), 42)

    def test_take_never_blocks_forever_on_impossible_request(self):
        from biopredict.ratelimit import TokenBucket
        # tokens > burst can never be satisfied; must return False at once.
        bucket = TokenBucket(rate=1.0, burst=2)
        bucket.tokens = 0
        start = time.monotonic()
        self.assertFalse(bucket.take(5, block=True))
        self.assertLess(time.monotonic() - start, 0.5)
        # zero rate never refills; blocking must also return False.
        bucket = TokenBucket(rate=0.0, burst=2)
        bucket.tokens = 0
        self.assertFalse(bucket.take(1, block=True))
        # timeout=0 means "do not wait", not "wait forever".
        bucket = TokenBucket(rate=0.001, burst=1)
        bucket.tokens = 0
        start = time.monotonic()
        self.assertFalse(bucket.take(1, block=True, timeout=0))
        self.assertLess(time.monotonic() - start, 0.5)

    def test_cached_get_strict_raises_on_failure(self):
        """strict=True must not be silently swallowed on the cached path."""
        from biopredict import net
        with mock.patch.object(cache, "cached_get_json", return_value=None), \
             mock.patch.object(cache, "cached_post_json", return_value=None), \
             mock.patch.object(cache, "cached_get_text", return_value=None):
            with self.assertRaises(RuntimeError):
                net.get_json("https://example.test/x", strict=True)
            with self.assertRaises(RuntimeError):
                net.post_json("https://example.test/x", {"a": 1}, strict=True)
            with self.assertRaises(RuntimeError):
                net.get_text("https://example.test/x", strict=True)
            self.assertIsNone(net.get_json("https://example.test/x"))
            self.assertIsNone(net.post_json("https://example.test/x", {"a": 1}))
            self.assertIsNone(net.get_text("https://example.test/x"))

    def test_decorators_preserve_metadata(self):
        from biopredict import ratelimit

        @ratelimit.rate_limited("test_key")
        def rate_limited_func():
            """docstring"""

        @ratelimit.circuit_protected("test_key")
        def circuit_func():
            """docstring"""

        self.assertEqual(rate_limited_func.__name__, "rate_limited_func")
        self.assertEqual(circuit_func.__name__, "circuit_func")
        self.assertEqual(rate_limited_func.__doc__, "docstring")
        self.assertEqual(circuit_func.__doc__, "docstring")
        self.assertTrue(hasattr(rate_limited_func, "__wrapped__"))
        self.assertTrue(hasattr(circuit_func, "__wrapped__"))


def stages_module_bucket():
    from biopredict.ratelimit import TokenBucket
    bucket = TokenBucket(rate=0.0, burst=1)
    bucket.tokens = 0
    return bucket


class M0EdgeCaseTests(unittest.TestCase):
    """M0 resolvers must degrade on empty/partial upstream data."""

    def test_cactus_whitespace_response(self):
        with mock.patch.object(m0_input.net, "get_text", return_value="   \n  "):
            self.assertEqual(m0_input.cactus_name_to_smiles("aspirin"), "")

    def test_cactus_skips_html(self):
        with mock.patch.object(m0_input.net, "get_text",
                               return_value="<html>error</html>"):
            self.assertEqual(m0_input.cactus_name_to_smiles("aspirin"), "")

    def test_formula_chembl_only_branch(self):
        chembl = {"KEY123": {
            "molecule_chembl_id": "CHEMBL1", "pref_name": "TestDrug",
            "max_phase": 4,
            "molecule_structures": {
                "canonical_smiles": "CC(=O)Oc1ccccc1C(=O)O"}}}
        with mock.patch.object(m0_input, "pubchem_formula_to_cids",
                               return_value=([], 0)), \
             mock.patch.object(m0_input, "chembl_by_formula", return_value=chembl), \
             mock.patch.object(m0_input, "pubchem_properties_bulk", return_value=[]), \
             mock.patch.object(m0_input, "chembl_batch_by_inchikeys", return_value={}):
            step = mock.Mock()
            best = m0_input.resolve_formula("C9H8O4", step, {}, [])
        self.assertIsNone(best["cid"])
        self.assertEqual(best["chembl_id"], "CHEMBL1")
        self.assertEqual(best["smiles"], "CC(=O)Oc1ccccc1C(=O)O")

    def test_formula_no_candidates_returns_none(self):
        with mock.patch.object(m0_input, "pubchem_formula_to_cids",
                               return_value=([], 0)), \
             mock.patch.object(m0_input, "chembl_by_formula", return_value={}):
            step = mock.Mock()
            self.assertIsNone(
                m0_input.resolve_formula("C9H8O4", step, {}, []))


class PipelineTests(unittest.TestCase):
    def test_stage_order(self):
        self.assertEqual(
            stages.get_registry().execution_order(),
            ["input", "functional", "structure3d", "labels", "kg", "report"])

    def test_dependencies_override_registration_order(self):
        """A declared dependency must run before its dependant, whatever the index."""
        from biopredict.contract import StepResult

        reg = stages.StageRegistry()
        for sid, idx in (("a", 0), ("b", 1), ("c", 2)):
            reg.register(type(f"{sid}Stage", (stages.BaseStage,), {}),
                         id=sid, index=idx)
        # Registering the dependant before its dependency, with a lower index,
        # is exactly the case the old in_degree bookkeeping missed.
        reg.register(type("dStage", (stages.BaseStage,), {}), id="d",
                     index=0, dependencies=["c"])
        order = reg.execution_order()
        self.assertLess(order.index("c"), order.index("d"))
        self.assertEqual(set(order), {"a", "b", "c", "d"})

    def test_cycle_falls_back_to_index_order(self):
        reg = stages.StageRegistry()
        for sid, idx in (("x", 2), ("y", 1)):
            reg.register(type(f"{sid}Stage", (stages.BaseStage,), {}),
                         id=sid, index=idx, dependencies=[("y" if sid == "x" else "x")])
        self.assertEqual(reg.execution_order(), ["y", "x"])

    def test_version_consistency(self):
        self.assertEqual(cli.PKG_VERSION, biopredict.__version__)

    def test_only_filter_rejects_unknown_stage(self):
        # cmd_run must fail cleanly instead of silently ignoring a typo.
        args = mock.Mock(query="aspirin", domain="", interactive=False,
                         out="", only="input,not_a_stage", no_cache=True)
        with mock.patch.object(cli, "load_config", return_value=mock.Mock(
                getboolean=lambda *a, **k: True)):
            self.assertEqual(cli.cmd_run(args), 2)

    def test_all_type_annotations_resolve(self):
        """Every public class/function annotation must resolve at runtime.

        A past edit deleted typing imports (and StepResult) from module headers
        while `from __future__ import annotations` kept plain imports working.
        get_type_hints is what tools/introspection call; it must not NameError.
        """
        import importlib
        import inspect
        import pkgutil
        import typing
        for info in pkgutil.walk_packages(biopredict.__path__, "biopredict."):
            if info.name.endswith("__main__"):
                continue
            mod = importlib.import_module(info.name)
            for name, obj in vars(mod).items():
                if name.startswith("_"):
                    continue
                if not (inspect.isclass(obj) or inspect.isfunction(obj)):
                    continue
                if getattr(obj, "__module__", None) != info.name:
                    continue
                with self.subTest(module=info.name, name=name):
                    typing.get_type_hints(obj)

    def test_confidence_notes_arax_degradation(self):
        result = m4_kg._confidence(
            [{"source": "ChEMBL"}],
            [{"source": "ChEMBL mechanism", "derived_from_model": False}],
            [{"term": "x"}], [], "", faers_kind="opentargets_filtered")
        self.assertIn("ARAX/RTX-KG2 无可用查询入口", result["mechanism_conf_basis"])


if __name__ == "__main__":
    unittest.main(verbosity=2)
