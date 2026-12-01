# Quick Commands to Finalize Your Repository Deliverables

Before submitting your GitHub repository, run through these four quick steps in RStudio / Terminal so your lockfile, agent files, and Git tags match everything documented in `README.md`:

---

## Step 1: Ensure `preventr` Is Captured & Generate `renv.lock` (Requirement #1)

Because `app.R` loads `preventr` conditionally via `requireNamespace("preventr", quietly = TRUE)`, make sure `preventr` is installed locally so `renv` records its exact version in `renv.lock`. Run this in your **R Console** inside the repository folder:

```r
if (!requireNamespace("renv", quietly = TRUE)) install.packages("renv")
if (!requireNamespace("preventr", quietly = TRUE)) install.packages("preventr")

# Initialize renv and snapshot all dependencies used in the project into renv.lock
renv::init(bare = TRUE)
renv::install(c("shiny", "bslib", "ggplot2", "ggiraph", "dplyr", "tidyr", "purrr", "preventr"))
renv::snapshot(packages = c("shiny", "bslib", "ggplot2", "ggiraph", "dplyr", "tidyr", "purrr", "preventr", "renv"), prompt = FALSE)
```

Verify that **`renv.lock`** was created in your project root, then check the exact versions recorded in `renv.lock` and update the version column in the `README.md` table if any minor version differs on your machine.

---

## Step 2: Check Coding Agent Files & Update Repo URL (Requirement #4)

1. In `README.md`, replace `<YOUR-GITHUB-REPO-URL>` on line 16 with your actual GitHub repository URL.
2. In Section 5 (`AI Use Statement`) of `README.md`, add any other AI tools used by you or your teammates (e.g., Claude Code, ChatGPT, GitHub Copilot).
3. If anyone on your team used a CLI coding agent (like Claude Code, Cursor, Codex, etc.), make sure `CLAUDE.md`, `AGENTS.md`, or `.cursorrules` is **not** ignored in `.gitignore` and is committed to the repository.

---

## Step 3: Commit Your Data Prep Script (Requirement #1)

If you have the R script you originally ran to build `nhanes_quantiles.rds` and `nhanes_analytic_cohort.rds` from the CDC `.XPT` files, place it in `scripts/prepare_nhanes.R` and commit it alongside the two `.rds` files so graders can see both the ready-to-run `.rds` artifacts and the reproducible preparation code.

---

## Step 4: Create & Push Your Two Tagged Releases (Requirement #3)

Git lets you tag both an earlier commit (the prototype tested with Megan and Srinidhi) and your final commit!

### Option A: If your user-study prototype commit is already in `git log`
```bash
# 1. Find the commit hash from Nov 24–26 used in the user study
git log --oneline

# 2. Tag that historical commit as the user-study prototype
git tag -a v0.1.0-pilot <PILOT-COMMIT-HASH> -m "Prototype evaluated in moderated user study"

# 3. Stage & commit your final app.R, README.md, and renv.lock (do NOT commit REPO_SETUP_STEPS.md if you want a clean repo)
git add app.R nhanes_quantiles.rds nhanes_analytic_cohort.rds renv.lock README.md
git commit -m "Final post-evaluation release with full hover tooltips, zero-flash caching, and documentation"

# 4. Tag the final release
git tag -a v1.0.0 -m "Final version incorporating usability study improvements"

# 5. Push commits and all tags to GitHub
git push origin main --tags
```

### Option B: If starting a fresh Git repo from local files (`app_independent_panels.R` -> final `app.R`)
If your earlier history wasn't committed to Git yet, commit the pilot version first, tag it, and then commit the final version on top:
```bash
# 1. Copy the pilot script into app.R, commit, and tag v0.1.0-pilot
cp app_independent_panels.R app.R
git add app.R nhanes_quantiles.rds nhanes_analytic_cohort.rds
git commit -m "Prototype version used in moderated pilot usability study"
git tag -a v0.1.0-pilot -m "Prototype evaluated in moderated user study"

# 2. Replace app.R with your final version, add README.md & renv.lock, commit, and tag v1.0.0
# (Copy final app.R back into place first!)
git add app.R README.md renv.lock
git commit -m "Final release with anti-flashing cache, full-slider hover tooltips, and README"
git tag -a v1.0.0 -m "Final version incorporating usability study improvements"

# 3. Push both commits and tags to GitHub
git push origin main --tags
```

*(Optional: On GitHub.com, go to **Releases -> Draft a new release**, select `v0.1.0-pilot` and `v1.0.0`, and click **Publish release** so both appear prominently in the right-hand Releases sidebar of your repo.)*