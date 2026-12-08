---
name: spherex-data-release
description: Update the SPHEREx tutorial notebooks in irsa-tutorials for a new SPHEREx data release (DR2, DR3, a new Quick Release, a reprocessing). Use this whenever someone mentions a new SPHEREx release, new SPHEREx collections or DOIs, a new SPHEREx Explanatory Supplement, new FLAGS bits, or asks to "update the SPHEREx notebooks", "test SPHEREx against irsatest", or prepare the SPHEREx release-day PR -- even if they only ask about one of those pieces.
---

# SPHEREx data-release update

This skill repeats the work done for DR1 (issue #392, released 2026-11-12).
Find every place in the SPHEREx notebooks that depends on the release, test against pre-release IRSA hosts, collect the answers that only other people can give, and land everything in one PR on release day.

Most of the time goes into waiting on other people, not editing code.
So the main job is to keep a written plan current, ask for missing information early, and do everything that does not depend on those answers right away.

## Files in this skill

- `references/touchpoints.md` -- every release-dependent spot in each notebook, as of the date at its top.
  Read this first; it is the work list.
  Notebooks merged after that date are not in it.
- `references/decisions.md` -- rules settled during DR1 and gotchas that cost time.
  Read before asking the user anything; most questions were already answered once.
- `scripts/check_release.sh <rel>` -- what is live for release `<rel>` (e.g. `dr2`) on the pre-release and production hosts, S3 buckets and docs.
- `scripts/run_release_test.py` -- executes notebooks against a pre-release host by changing only a copy of each, and reports any cell errors.

## Workflow

### 1. Start a plan file

Create `SPHEREX_<REL>_PLAN.md` at the repo root and add it (and any local test folder) to `.git/info/exclude` so it never gets committed.
Put a short "RESUME HERE" block at the top: branch, last commit, what is blocked and on whom, next actions.
Update it at the end of every work chunk.
The work spans weeks and many sessions, and this file is the only thing that carries over.

Work on a branch named `spherex-<rel>` off `main`.
It must not merge before the release is public.

### 2. Find out what exists

Run `scripts/check_release.sh <rel>` (needs IRSA VPN for the pre-release hosts).
It reports, for TAP, SIA, IBE, S3 and the supplement PDF, whether the new release is visible.
Record the results as a "data products needed" table in the plan (product, which notebook uses it, test location, available yes/no, date checked).
Re-run it whenever something might have changed.

### 3. Ask early for what only people can provide

Send these questions as soon as the release date is known.
Draft each as a paste-ready message in a fenced code block.
Keep each one short and specific.

- **IRSA** (archive/backend staff): When will the new SIA collections be loaded on the pre-release hosts (irsadev, irsatest), so the notebooks can be tested? What will the collections be named?
  Will `cloud_access` be filled in those rows? (The Source Discovery Tool reads its S3 paths from it. Check it in SIA results, e.g. with `scripts/check_release.sh`: TAP's `ivoa.obscore` leaves it blank even when SIA fills it.)
  Will the data be on a staging S3 bucket, and when does it move to the public one?
- **IRSA** (DOIs): the DOI for the new release.
  It is usually not available until close to release.
  Once it exists, the release's overview page on IRSA lists it.
- **SSDC**: a copy of the new Explanatory Supplement, or confirmation that the online one is current.
  Ask about any new FLAGS bits and which ones should count as bad for photometry.

Decide with the user which releases the notebooks should show after this release (after DR1 they show DR1 and QR3).
Then decide what happens if the pre-release load does not come through (for DR1 the fallback was letting the tutorials go out a few days after release).
Set a date to follow up and write it in the plan.

### 4. Make the changes

Go through `references/touchpoints.md` notebook by notebook, plus any SPHEREx notebook merged after its date.
Write the notebooks with production URLs and the new release's names, as they should read on release day.
Never put test hosts or test switches in the notebooks; `scripts/run_release_test.py` points a copy at the pre-release host instead.
In order of how early they can be done:

1. TAP notebooks (`spherex_cutouts.md`, `spherex_psf.md`, SDT sec. 12): testable as soon as the release is in TAP on a pre-release host.
   The spectrophotometry tool also queries TAP, but it reads its files from S3 with `s3fs`, so it can be tested only once the data is in the bucket it reads (see step 5).
2. Header-driven code and text: open one new-release image and compare its extensions, FLAGS `MSKN*` keywords and `L2 N_*` counts with what the notebooks say and parse (see touchpoints).
   New flags or renamed keywords break code silently: the DR1 photometry recorded no flags at all until the parser was fixed.
3. SIA notebooks (`spherex_intro.md`, SDT secs. 6-11): use the collection names IRSA gives, and confirm them on the pre-release host as soon as they are loaded (`check_release.sh` lists them).
   If the names are not known yet, follow the previous release's pattern (`spherex_qr3`, `spherex_qr3_deep`, `spherex_qr3_cal` became `spherex_dr1`, `spherex_dr1_deep`, `spherex_dr1_cal`), and keep "confirm the collection names" open in the plan until they are.
4. Narrative: supplement link and table number, DOIs, release wording on the landing page.

Commit in small, single-purpose commits and push to the fork.
Ask before committing, and say in the plan what each commit did.

### 5. Test every notebook end to end

Run whole notebooks, not selected cells.
A DR1 test that ran only some cells of the Source Discovery Tool, with a 2MASS star standing in for secs. 9-11, passed while sec. 6 was silently picking a D5 image instead of D4 (see decisions.md).

`scripts/run_release_test.py` copies each notebook's folder, points the copy at the pre-release host (TAP, SIA, cutout and HiPS URLs, reads from `s3://nasa-irsa-spherex/` or a staging bucket through that host's IBE mirror, and Firefly through that host's viewer), executes every cell and lists the errors.
Run each notebook in a kernel made from its own conda env, so the test also checks that the env works.
For example, for the SDT (its env includes SExtractor):

```bash
conda env create -f tutorials/spherex/spherex_source_discovery/conda-spherex_sdt.yml
conda run -n spherex_sdt python -m ipykernel install --user --name spherex_sdt
python .claude/skills/spherex-data-release/scripts/run_release_test.py \
  tutorials/spherex/spherex_source_discovery/spherex_source_discovery_tool_demo.md \
  --kernel spherex_sdt --out <your excluded test folder>
```

Run it with any Python that has `jupytext` and `nbclient`.
Notebooks that share an env can be listed together.
It exits with status 1 if any cell, including its own setup cell, raised an error.
It does not redirect S3 reads made through `s3fs` or `https://<bucket>.s3.amazonaws.com` URLs (the spectrophotometry tool), so those notebooks can be tested only once the data is in the bucket they read.

Then open the executed copies and check the results, not just the error count.
Ask the user to look at the Firefly tabs it opens.
For the SDT: sec. 6 must pick D2 and D4, the hard-coded `selected_ids` source must exist, and its spectrum should look like a real source.
For DR1 the SDT ran 33 code cells with 0 errors; SExtractor found 79 sources and #65 was 40th by flux; the spectrum had 276 points, 0.75-4.99 um, median S/N about 11, 50 points with a `bad_flags` pixel in the aperture.

### 6. Release day

Keep a release-day checklist in the plan from the start and refine it as answers arrive.
Its final shape for DR1 is in `references/decisions.md` under "Release-day checklist".
Open a draft PR well before release so it can be reviewed, with the checklist in the PR description.

As the last checklist item, update this skill with what was learned (see below).

## Keeping this skill current

After each release, update `references/touchpoints.md` from `main` (new values, new notebooks, and the date at the top), add new decisions and gotchas to `references/decisions.md`, and fix anything in this file that was wrong.
Leave out people's names: say which group to ask (IRSA, SSDC), not who.
