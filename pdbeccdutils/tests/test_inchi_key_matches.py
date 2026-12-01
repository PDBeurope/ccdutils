from pdbeccdutils.core import ccd_reader
from pdbeccdutils.tests.tst_utilities import cif_filename

sample_ccd_with_inchi_problems = ["7OM", "ASX", "CDL", "0OD"]


class TestIn:
    @staticmethod
    def test_inchikeys_from_rdkit_and_ccd_match(component):
        if component.id not in sample_ccd_with_inchi_problems:
            assert component.inchikey == component.inchikey_from_rdkit

    @staticmethod
    def test_inchikey_from_rdkit_matches_ccd_connectivity_only():
        # CDL has matching 14-char connectivity layer but different stereo layer
        cdl = ccd_reader.read_pdb_cif_file(cif_filename("CDL")).component
        assert cdl.inchikey[:14] == cdl.inchikey_from_rdkit[:14]
        assert cdl.inchikey != cdl.inchikey_from_rdkit
        assert not cdl.inchikey_from_rdkit_matches_ccd(connectivity_only=False)
        assert cdl.inchikey_from_rdkit_matches_ccd(connectivity_only=True)

    @staticmethod
    def test_inchikey_from_rdkit_matches_ccd_missing_inchikeys():
        # ASX has empty CCD InChIKey and RDKit fails to compute one (returns "")
        asx = ccd_reader.read_pdb_cif_file(cif_filename("ASX")).component
        assert asx.inchikey == ""
        assert asx.inchikey_from_rdkit == ""
        assert not asx.inchikey_from_rdkit_matches_ccd(connectivity_only=False)
        assert not asx.inchikey_from_rdkit_matches_ccd(connectivity_only=True)

    @staticmethod
    def test_inchikey_from_rdkit_matches_ccd_full_match():
        eoh = ccd_reader.read_pdb_cif_file(cif_filename("EOH")).component
        assert eoh.inchikey_from_rdkit_matches_ccd(connectivity_only=False)
        assert eoh.inchikey_from_rdkit_matches_ccd(connectivity_only=True)
