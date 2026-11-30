# GeNor software note (draft)

Draft arXiv note for citing GeNor. Not submitted anywhere.

Build: `cd paper && latexmk -pdf genor.tex` (or `pdflatex genor; bibtex genor; pdflatex genor; pdflatex genor`).
Only standard packages that arXiv ships are used. Build by-products are listed in `.gitignore`.

Open TODOs (shown in red in the PDF):

- Affiliation, email, ORCID, submission date.
- Rerun `genor mr run` on the bundled example and confirm the MR numbers quoted from `docs/validation.md`.
- Update the fast-suite test count (115 at drafting) and decide whether to run and report the slow LDSC golden test.
- Archive the release (for example a Zenodo DOI) and cite the version in Availability.
- Acknowledgements, funding, competing interests.
- arXiv category (suggested: q-bio.GN, cross-list cs.SE or cs.AI).
