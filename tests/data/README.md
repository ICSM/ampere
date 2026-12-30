# Test data

Small, public, redistributable data files that tests read. Every file here
states where it came from, how to verify it and why ampere may redistribute
it. A file whose basis is ever ruled insufficient is removed with one
`git rm`: every test that reads one skips by name without it, and most
also know how to download it to a cache.

## `contest-2008-binary.oifits`

| | |
|---|---|
| What | The binary-star verification data set of the 2008 Optical/IR Interferometry Imaging Beauty Contest (Cotton et al. 2008, *Proc. SPIE* 7013, 70131N): simulated CHARA/MIRC H-band data of a binary, OIFITS revision 1 — `OI_ARRAY` (six stations), `OI_TARGET`, `OI_WAVELENGTH` (eight channels, 1.50–1.75 µm), `OI_VIS2` (75 rows) and `OI_T3` (100 rows); no `OI_VIS`. |
| Size | 83 520 bytes |
| SHA-256 | `2476bd412d25ddf9af3ee7002f8998a1e1e6f9fbbfbc60310b7412310c235005` |
| Pinned URL | <https://raw.githubusercontent.com/emmt/OIFITS.jl/0978576aeb42e25fa56223853997d9ddf79c83ac/test/contest-2008-binary.oifits> |
| Known truth | Separation 5.0 mas, position angle 30° east of north from the bright to the faint component, brightness ratio 8.9, uniform-disc diameters 1.2 mas (primary) and 0.75 mas (secondary); the field tapered with a 15 mas FWHM Gaussian (the contest's `CONTENTS.md`). |
| Read by | `tests/interferometry/test_oifits.py` (W6.12) |

**Redistribution basis.** The contest data were released publicly by the
organisers of the IAU/SPIE interferometry imaging beauty contest for anyone to
use in testing image-reconstruction and model-fitting software, and that is
what they are used for here. The copy vendored here is the one redistributed in
the MIT-licensed [OIFITS.jl](https://github.com/emmt/OIFITS.jl) repository
(the pinned commit above), whose licence permits redistribution. Vendoring
was confirmed by Peter Scicluna at the W6.12 dispatch (2026-10-05).

**Verifying.** `sha256sum tests/data/contest-2008-binary.oifits` must print
the checksum above; the test checks it too, on the vendored copy and on a
downloaded one.

## `jw01536-o027_t008_miri_p750l_x1d.fits`

| | |
|---|---|
| What | A JWST MIRI low-resolution-spectrometer fixed-slit spectrum (`EXP_TYPE` `MIR_LRS-FIXEDSLIT`, detector `MIRIMAGE`, prism `P750L`) of the A-type flux standard BD+60 1753: programme 1536 (an absolute-flux-calibration programme, public with no exclusive-access period), observation 027, visit 001, observed 2022-07-08; the level-3 (`calwebb_spec3`) `x1d` product, calibrated with pipeline `CAL_VER` 3.0.0 and context `jwst_1584.pmap`. One `EXTRACT1D` table (`SRCTYPE` `POINT`, `SLTNAME` `MIR_LRS-FIXEDSLIT`) of 388 rows, 3.34–14.02 µm, written from long to short wavelength; `WAVELENGTH` in µm, `FLUX`/`FLUX_ERROR` in Jy, `SURF_BRIGHT`/`SB_ERROR` in MJy/sr; and the pipeline's `ASDF` extension. |
| Size | 195 840 bytes |
| SHA-256 | `16407b30bbf4bf86837e894cc39b702bf17207a0b7ca7bd56c26d7f23efba886` |
| Pinned URL | <https://mast.stsci.edu/api/v0.1/Download/file?uri=mast:JWST/product/jw01536-o027_t008_miri_p750l_x1d.fits> (MAST's portal download, no token needed) |
| Known truth | The file's own structure: the first and last rows are padding (`DQ` = 1, `DO_NOT_USE`; a `NaN` flux; a zero uncertainty), the last repeating the wavelength of the row before it, and no other `DQ` bit is set; the flux falls from about 32 mJy at 3.3 µm to about 3.5 mJy at 14 µm, the Rayleigh–Jeans tail of an A star. |
| Read by | `tests/spectroscopy/test_jwst.py` (W7.3) |

**Redistribution basis.** JWST data are produced by NASA, ESA and CSA and
served by MAST at STScI; once a programme's exclusive-access period lapses
(calibration programmes have none) they are public. MAST's data-use policy
(<https://archive.stsci.edu/publishing/data-use>) states that "most data hosted
at MAST are in the public domain … and therefore do not have restrictions on
use", the copyrighted exceptions being the Digitized Sky Survey and the Guide
Star Catalogs, not JWST; it asks only that publications acknowledge the
mission and STScI. Vendoring a product under a megabyte was confirmed by Peter
Scicluna at the W7.3 dispatch (2026-10-09).

**Verifying.** `sha256sum tests/data/jw01536-o027_t008_miri_p750l_x1d.fits`
must print the checksum above; the test checks it too, on the vendored copy and
on a downloaded one.

## `cassis_yaaar_spcfw_5295616t.fits`

| | |
|---|---|
| What | The Spitzer IRS low-resolution spectrum of HD 105 (AOR key 5295616, programme 148, `IrsStare`, observed MJD 52987.848) as served by CASSIS, the Cornell Atlas of Spitzer/IRS Sources (IRSA): a `SPITZER-YAAAR` product with one primary HDU of 387 rows and 16 columns named by `COLnnDEF` cards (wavelength, flux, three errors, calibration offset uncertainty, sky and its error, module, order, nod, status, three flags and an unnamed column of zeros), fluxes in Jy (`BUNIT`), wavelengths in micron. The file the legacy `examples/star_disc.py` reads. |
| Size | 34 560 bytes |
| SHA-256 | `205f6cbe95d76088438f97dc028d8bcc5b78b75b06cdebd57fcdfa0c5afd7340` |
| Pinned URL | <https://raw.githubusercontent.com/ICSM/ampere/a56ededfcf8b9124cfd794278c67ac688da3b45b/examples/star_disc/cassis_yaaar_spcfw_5295616t.fits> (the copy pull request #82 supplied; the CASSIS download it came from was not recorded) |
| Known truth | The file's own structure: modules 0 to 3, orders 1 to 3, 27 wavelengths shared by a nominal and a bonus order, `status`, `flag2` and `flag3` zero throughout and `flag1` 0, 1 or 2. |
| Read by | `tests/spectroscopy/test_cassis.py` and `examples/star_disc` (which reads its own copy) (W8.10) |

**Redistribution basis.** CASSIS's atlas is a public archive of
*Spitzer*/IRS products (NASA/IPAC, IRSA), and the file is one such product.
Vendoring it on that basis was ruled by Peter Scicluna as D10 on 2026-10-15.
The file asks that CASSIS be cited (Lebouteiller et al. 2011, *ApJS* 196, 8;
<https://cassis.sirtf.com/atlas/paper>).

**Verifying.** `sha256sum tests/data/cassis_yaaar_spcfw_5295616t.fits` must
print the checksum above; the test checks it too, on the vendored copy and on a
downloaded one.

## `casa_simulated.uvfits` and `casa_simulated.npz`

| | |
|---|---|
| What | A UVFITS that CASA's `exportuvfits` wrote from a **simulated** measurement set, and the truth beside it: the measurement set's own columns (`UVW`, `DATA`, `WEIGHT`, `FLAG`, times, antennas, channel frequencies), read back with CASA's table tool. No telescope data are in either. Four antennas at two times (12 rows), two spectral windows of two channels (one rising in frequency, one falling), products XX and YY, noiseless. |
| Size | 34 560 bytes and 6 978 bytes |
| SHA-256 | `7dec35cdd55417232b711b8fa8cbad914540596ef1682f714ab3d1392aa18df8` (`.uvfits`), `55ce69a5c0dc2d8f65dc10c4a8eff19a0751692a0555bbdb732d22f48a1fd276` (`.npz`) |
| Written by | CASA 6.7.6-14 (`casatools` and `casatasks` 6.7.6.14 from PyPI, Python 3.12) on 2026-12-27, with `tests/interferometry/casa/generate.py OUTPUT_DIR fixture`; that script's docstring says how to set CASA up |
| Known truth | A point source 1.3 arcsec east and 0.5 arcsec south of the phase centre, of Stokes I, Q, U, V = 1, 0.2, 0.1, 0.05 Jy (XX 1.2 Jy, YY 0.8 Jy), in CASA's phase convention, `exp(+2 pi i (u x + v y))`. The file states `BUNIT = 'UNCALIB'` and `ORIGIN = 'casacore'`, as CASA's exports do. |
| Read by | `tests/interferometry/test_uvtable_casa_layout.py` (W8.12) |

**Redistribution basis.** Both files are this project's own output, from its own
script and a made-up source. Committing one small simulated CASA export was
ruled by Peter Scicluna on 2026-12-27.

**Verifying.** `sha256sum tests/data/casa_simulated.*` must print the checksums
above; the test checks them too.

## `pionier_kw_hya_1.fits`, `pionier_kw_hya_2.fits`, `pionier_nn_del_1.fits`, `pionier_nn_del_2.fits`

| | |
|---|---|
| What | Calibrated VLTI/PIONIER H-band data (OIFITS revision 1) of the eclipsing binaries KW Hya and NN Del, two consecutive observations of each on one night: the ESO archive's reduced products (`SCIENCE.VISIBILITY`), written by `pndrs` v3.53 and v3.74. Four telescopes (stations A0, G1, J2, J3), so each file has `OI_VIS2` (6 baselines) and `OI_T3` (4 triangles) in 6 channels, 1.52–1.76 µm for KW Hya and 1.52–1.77 µm for NN Del; no `OI_VIS`, and no flagged sample. **Committed exactly as downloaded, headers included**, as ESO's policy requires; do not trim or rewrite them. |
| Read by | `tests/interferometry/test_vlti_binaries.py` and `examples/vlti_binary` (W8.36) |
| Known truth | Gallenne et al. 2019, *A&A* 632, A31 (<https://arxiv.org/abs/1910.03393>), Table 1: the secondary's offset from the primary, east and north, and the flux ratio, secondary over primary. KW Hya at HJD 2457482.575: 1.332 and 0.365 mas, 46.0 ± 0.2 per cent. NN Del at HJD 2458016.615: 0.113 and 4.637 mas, 59.0 ± 0.4 per cent. |
| Downloaded | 2026-12-30, from the ESO Science Archive Facility, without a login: `https://dataportal.eso.org/dataPortal/file/<product id>` |

| File | ESO product id | Programme | Mid-exposure MJD | Size (bytes) | SHA-256 of the committed copy |
|---|---|---|---|---|---|
| `pionier_kw_hya_1.fits` | `ADP.2017-04-04T14:22:19.917` | 097.D-0025(A) | 57482.0661 | 83 520 | `92c64e015ec5f441ddc3683656c78d2e2e0c7cb7bf2a49a4258f68fe673e69a7` |
| `pionier_kw_hya_2.fits` | `ADP.2017-04-04T14:22:19.923` | 097.D-0025(A) | 57482.0845 | 83 520 | `459f16d4091b5bf4cd9aa1f492b82f1805e837559346240536db5e4ac4594bbe` |
| `pionier_nn_del_1.fits` | `ADP.2017-10-13T01:36:26.658` | 097.D-0025(A) | 58016.1067 | 86 400 | `7b25ff6401377a6e437b5f2c3c4da4822442d264f57880a077e1dc2320311704` |
| `pionier_nn_del_2.fits` | `ADP.2017-10-13T01:36:26.661` | 097.D-0025(A) | 58016.1241 | 86 400 | `7622c8ab2661c9a7bd0cdd5ae7e66fad0da08b72608a95121ed81a76933f5cd5` |

**Credit.** Based on observations collected at the European Organisation for
Astronomical Research in the Southern Hemisphere under ESO programme
097.D-0025(A), and/or processed data created thereof. Based on data obtained
from the ESO Science Archive Facility with DOI
<https://doi.org/10.18727/archive/48>. Work that uses PIONIER data should cite
Le Bouquin et al. 2011, *A&A* 535, A67.

**Redistribution basis.** ESO's data access policy
(<https://archive.eso.org/cms/eso-data-access-policy.html>) puts the archive's
data, "both raw and processed", under the Creative Commons Attribution 4.0
International licence (CC BY 4.0,
<https://creativecommons.org/licenses/by/4.0/>) and lets third parties
distribute them, provided that ESO is credited and "the file headers
preserved". Nothing in the files was changed. Vendoring them was ruled by Peter
Scicluna on 2026-12-30. The files come from ESO and nowhere else: the copies in
the JMMC's OiDB are under a non-commercial licence (CC BY-NC-SA 4.0) and must
not be used here, and PIONIER products added to ESO's archive since September
2023 come through OiDB, so they would need a licence check of their own.

**Verifying.** `sha256sum tests/data/pionier_*.fits` must print the checksums
above; the tests check them too. **A fresh download never matches**: ESO writes
the time of the download into the last `COMMENT` card of the primary header
(`processed by hotfly version 2.0 on …`, or `2.1` in `pionier_nn_del_2.fits`), so every copy has its own checksum.
To compare one with these, compare the tables, not the bytes. No test downloads
them.

## `filters.csv`

| | |
|---|---|
| What | The 42-row list of filters attached to ampere's issue #84 by Jonathan Marshall: a name for each filter and its SVO identifier, no header, CRLF line ends, no final newline (the legacy `makeFilterSet.py` input). Ten rows are ALMA bands, which the SVO does not hold; two, `Roman/WFI.FPrism` and `Roman/WFI.FGrism`, are not SVO identifiers either (the service's are `Roman/WFI.Prism` and `Roman/WFI.Grism`), and the tests rely on that. |
| Size | 1 180 bytes |
| SHA-256 | `fe158d81ebb241b81f4db4cd4c3eda0cfb657f5fbedaf2ca7ac56c0f2a94f93a` |
| Pinned URL | <https://github.com/user-attachments/files/33604695/filters.csv> |
| Read by | `tests/photometry/test_library.py` (W8.5) |

**Redistribution basis.** Written by an ampere author and posted on the
project's own public issue for inclusion in ampere.

## Files a developer may fetch: `svo/` and `hd105_vizier_sed.vot`

Two further paths are **not part of the repository**, by Peter Scicluna's ruling
on W8.5; do not add them to git. The photometry tests do not need them: they write
their own synthetic VOTables in the services' layouts
(`tests/photometry/conftest.py`), and the one row that asks the SVO itself runs only
with `AMPERE_NETWORK_TESTS=1`. A few rows also check the services' real replies.
They look at exactly these two paths, and skip when a file is absent.

| Path | What the tests expect | Read by |
|---|---|---|
| `svo/<Facility>/<Instrument.Band>.vot` | The SVO Filter Profile Service's VOTables for 39 filters, in the layout of a `FilterLibrary` cache: the 30 identifiers of `filters.csv` that the service holds, the Roman prism and grism under their right names, 2MASS J, H and Ks, and WISE W1 to W4. All 39 must be there. Each file's own `WavelengthPivot` and `ZeroPoint` are the known truth. | `tests/photometry/test_library.py` |
| `hd105_vizier_sed.vot` | The reply of VizieR's photometry service for HD 105 within 3 arcsec. | `tests/photometry/test_catalogue.py` |

To fetch them, from the repository root:

```sh
PYTHONPATH=tests python -c "
from ampere.photometry import FilterLibrary
from photometry.conftest import real_names
FilterLibrary(cache='tests/data/svo').fetch(*real_names())"
curl -o tests/data/hd105_vizier_sed.vot \
    'https://vizier.cds.unistra.fr/viz-bin/sed?-c=HD105&-c.rs=3'
```

Neither service is versioned, so a later reply may differ in a number the tests
pin. The SVO asks users of its service for this acknowledgement, and for
citations of Rodrigo et al. (2012, 2020, 2024):
*This research has made use of the SVO Filter Profile Service "Carlos Rodrigo",
funded by MCIN/AEI/10.13039/501100011033/ through grant PID2023-146210NB-I00.*
VizieR asks that the service and the catalogues used be cited (Ochsenbein, Bauer
& Marcout 2000, *A&AS* 143, 23).

## `spec-0266-51602-0001.fits`

| | |
|---|---|
| What | The Sloan Digital Sky Survey DR17 optical spectrum of one object, plate 266, MJD 51602, fibre 1, in the "lite" per-object form: the primary header, the `COADD` table (3835 rows; `flux` in 1e-17 erg/s/cm²/Å, `loglam`, `ivar`, `and_mask`, `or_mask`, `wdisp`, `sky`, `model`), `SPECOBJ` and `SPZLINE`. 14 pixels have a non-zero `and_mask`; none has `ivar` = 0. |
| Size | 172 800 bytes, as served: not reduced or rewritten |
| SHA-256 | `2cc165705a3eddbd68bc3daca83fdea2fbec0aab3708fea26284c137230fbf42` |
| URL | <https://data.sdss.org/sas/dr17/sdss/spectro/redux/26/spectra/lite/0266/spec-0266-51602-0001.fits> |
| Fetched | 2026-12-28 |
| Read by | `tests/spectroscopy/test_specutils.py` (W8.11) |

**Redistribution basis.** The SDSS data-use policy states: "All SDSS data
released in our public data releases is considered in the public domain"
(<https://www.sdss4.org/collaboration/>, "Data Use Policy", read 2026-12-29).
DR17 is a public release, served without authentication by the SDSS Science
Archive Server. SDSS asks that papers using SDSS-IV data carry its
acknowledgement, given on the same page; no page read names a licence for the
data or speaks of copies in other repositories.

**Verifying.** `sha256sum tests/data/spec-0266-51602-0001.fits` must print the
checksum above; the test checks it too.
