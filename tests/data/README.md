# Test data

Small, public, redistributable data files that tests read. Every file here
states where it came from, how to verify it and why ampere may redistribute
it. A file whose basis is ever ruled insufficient is removed with one
`git rm`: every test that reads one skips by name without it, and most
also know how to download it to a cache (the photometry files' tests do not).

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

## `svo/`

| | |
|---|---|
| What | A snapshot of the SVO Filter Profile Service: 39 filters, each the VOTable the service returned, byte for byte, as `<Facility>/<Instrument.Band>.vot`, which is the layout of a `FilterLibrary` cache (`FilterLibrary(cache="tests/data/svo", offline=True)` reads it). They are the 30 identifiers of `filters.csv` that the service holds, the Roman prism and grism under their right names, 2MASS J, H and Ks, and WISE W1 to W4. |
| Size | 1 598 142 bytes in all |
| SHA-256 | One line per file in `svo/SHA256SUMS` |
| URL | `https://svo2.cab.inta-csic.es/theory/fps/fps.php?ID=<Facility>/<Instrument.Band>`, fetched 2026-12-24 (the service is not versioned; its pages gave their last update as 2026-12-09) |
| Known truth | Each file's own `WavelengthPivot` and `ZeroPoint`. The library computes the pivot from the curve and agrees to better than 1e-6 for all 39, with the photon or the energy definition according to `DetectorType`. |
| Read by | `tests/photometry/` (W8.5) |

**Redistribution basis.** The service publishes the curves for use in the
Virtual Observatory and asks for an acknowledgement and citations; the page that
says so states no licence, for or against redistribution. The snapshot is a small
test fixture, attributed here, called for by the W8.5 item text. **Not yet
confirmed by Peter Scicluna, so the files are not in this branch: they are
held on the local branch `w8.5-photometry-filter-library` and join the
repository on his word. Until then the tests that read them skip
(the others run on invented data in the same layout); nothing is downloaded.**

*This research has made use of the SVO Filter Profile Service "Carlos Rodrigo",
funded by MCIN/AEI/10.13039/501100011033/ through grant PID2023-146210NB-I00*
(Rodrigo et al. 2012, 2020, 2024).

**Verifying.** `cd tests/data/svo && sha256sum -c SHA256SUMS`; the tests check it
too when the directory is present.

## `hd105_vizier_sed.vot`

| | |
|---|---|
| What | VizieR's photometry service's reply for HD 105 within 3 arcsec: 427 rows, `_tabname` the catalogue, `sed_freq` in GHz, `sed_flux` and `sed_eflux` in Jy, `sed_filter` VizieR's name for the filter. Most filters repeat, one row per catalogue that copies the measurement. |
| Size | 98 620 bytes |
| SHA-256 | `ef6227b5fc0f2963ec050b57ef240626631fe8cfa4001b139b28e78ffc5e680f` |
| URL | <https://vizier.cfa.harvard.edu/viz-bin/sed?-c=HD105&-c.rs=3>, fetched 2026-12-24 (a mirror; the CDS server was offline). A new query need not return the same bytes, so the tests that read it skip without it. |
| Read by | `tests/photometry/test_catalogue.py` (W8.5) |

**Redistribution basis.** Published flux measurements of one star, compiled by
the CDS from public catalogues. VizieR asks that the service and the catalogues
used be cited (Ochsenbein, Bauer & Marcout 2000, *A&AS* 143, 23). **Not yet
confirmed by Peter Scicluna, so the files are not in this branch: they are
held on the local branch `w8.5-photometry-filter-library` and join the
repository on his word. Until then the tests that read them skip
(the others run on invented data in the same layout); nothing is downloaded.**
