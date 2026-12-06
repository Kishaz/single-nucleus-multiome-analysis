# Artwork used in the study-design figure

Icons from Bioicons (https://bioicons.com), taken from the project's own
repository at https://github.com/duerrsimon/bioicons, path `static/icons/cc-0/`.

Every icon here is **CC0 1.0 Universal** (public domain dedication). CC0 waives
copyright, so none of these requires attribution to be used or redistributed.
The authors are credited below anyway, because they should be, and because a
reviewer asking where the artwork came from should find the answer here.

The `.svg` is the file as downloaded, in its original colours. The `.png`
beside it is that file rendered once with Inkscape 1.4 at 1200 px wide on a
transparent background, then converted to greyscale by Rec. 709 luminance
with the alpha channel untouched;
the figure script reads the PNG, so building the figure needs no SVG renderer
and no network.

| file | author | source path under `static/icons/cc-0/` | licence | svg md5 |
|---|---|---|---|---|
| `patient.svg` | Marcel Tisch | `Human_physiology/Marcel_Tisch/patient.svg` | CC0 1.0 | `494a28af4fbb` |
| `droplet.svg` | Xi Chen | `Lab_apparatus/Xi-Chen/singlecell_droplet_overloading.svg` | CC0 1.0 | `5f4578a1fc24` |
| `tn5.svg` | umasstr | `Nucleic_acids/umasstr/Transposase_Tn5_ATAC_chromatin.svg` | CC0 1.0 | `a73e373ae35d` |
| `reads.svg` | umasstr | `Genetics/umasstr/Illumina_sequencing_reads.svg` | CC0 1.0 | `8e1abf9f7abb` |
| `umap.svg` | James Lloyd | `Scientific_graphs/James-Lloyd/SingleCell_Clustering_DataReduction_UMAP.svg` | CC0 1.0 | `8dd9d3ac73de` |
| `chromatin.svg` | Pauline Franz | `Nucleic_acids/Pauline_Franz/chromatin-histones.svg` | CC0 1.0 | `549da4712d52` |
| `database.svg` | OpenClipart | `Molecular_modelling/OpenClipart/database.svg` | CC0 1.0 | `9d4e9e49cedb` |

## Servier Medical Art

`urinary_male.png` is "Urinary tract" (male) from Servier Medical Art,
https://smart.servier.com/smart_image/urinary-tract-overview/, downloaded as
`App_urinaire_homme.png` (md5 `965cc2696848`). It is the only item here that is not
CC0.

Servier Medical Art is licensed **CC BY 4.0**, which *does* require
attribution. The credit line must appear wherever the figure is published:

> Parts of the figure were drawn using pictures from Servier Medical Art,
> licensed under CC BY 4.0 (https://creativecommons.org/licenses/by/4.0/).
> Servier Medical Art by Les Laboratoires Servier, https://smart.servier.com.

It is supplied as PNG because Servier serves raster downloads; the other
artwork here is vector and is rendered locally.

## `prostate.png`

The bladder and prostate, cropped from the Servier male urinary tract
(`urinary_male.png`) to the band holding the bladder, the bladder neck and the
prostate. md5 `7c2d137a54ce`, 355 x 708 px.

CC BY 4.0 permits adaptation, so the crop is allowed; the Servier credit line
above applies to it unchanged.

Resolution is the one compromise. Servier publishes this drawing only as a
795 x 1769 PNG - the single-image download, the category page and the
`SMART-Urinary-system.pptx` set all carry the same raster, and the slides hold
no vector geometry - so the crop cannot be re-rendered larger. At the 17 mm it
occupies in the figure it prints at about 520 dpi. That is under the 600 dpi
this project draws at, and above the 300 dpi journals ask for. If a
higher-resolution prostate with a verifiable licence turns up, it drops
straight in here.

An illustration supplied by the author was considered and not used: its source
and licence could not be established, and at 315 x 268 px it printed at
246 dpi. Nothing of unknown provenance goes into the submission.

## Colour, as finally used

The PNGs the figure reads are greyscale. Every other figure in this paper is
black and grey, with plum and ochre reserved for the two Gleason groups, so
colour artwork would have read as foreign and would have competed with the
one distinction the colours are there to carry.

Greyscale was the first pass and is no longer what ships. Colour now carries
meaning per element: the patient silhouettes stay grey because they are a
count rather than a measurement, the prostate is tinted brown, and the
encapsulation and Tn5 icons and the UMAP keep the colours they were drawn in.

The greyscale conversion that remains in use is Rec. 709 luminance, alpha
preserved, applied to the PNG only: the `.svg` files keep their original colours, so re-rendering with
Inkscape and skipping the conversion brings the colour back. `urinary_male.png`
is also left in colour, as the unmodified Servier file of record; `prostate.png`
is the crop taken from it and is greyscale like the rest.

`umap.png` has had its own axis rules cropped off, so the figure can draw the
short corner arrows `umap_corner()` uses everywhere else in the paper rather
than carry a second, different axis style.

`prostate.png` is re-cropped from the untouched colour `urinary_male.png` and
mapped onto a brown ramp by luminance.
