# Packaging

The repository builds three independent artifacts, a Python package, a Rust binary and a C
binary, and each is its own Bioconda package:

| package | built from | provides | depends on |
|---|---|---|---|
| `disassembler` | `src/disassembler/` (`noarch: python`) | the `disassembler` CLI: `stratify`, `walk`, `tile`, `merge`, `sieve` | `logan-walker`, `kmer-diversity-sieve` and biopython |
| `logan-walker` | `walker/` | `logan-walker` | `graphaligner ==1.0.17b` |
| `kmer-diversity-sieve` | [stevenweaver/kmer-diversity-sieve](https://github.com/stevenweaver/kmer-diversity-sieve) | `l1_pipeline_serial` | |

```text
            disassembler
           /            \
   logan-walker   kmer-diversity-sieve
        |
   graphaligner
```

So `conda install -c conda-forge -c bioconda disassembler` installs everything the CLI calls.
The walker and the sieve are packaged separately because each is useful on its own.

From 0.2.0 that is the whole list. `walk` and `tile` write the alignment themselves, so MAFFT
is no longer a dependency; no tool builds a tree, so neither is FastTree; and `requests` went
with `harvest`, its only user (`tile -d` reads a Galaxy dataset with the standard library).
Which tool needs what:

| tool | runs |
|---|---|
| `stratify` | nothing external |
| `walk` | `logan-walker`, which runs GraphAligner |
| `tile` | nothing external (biopython, for the genetic codes) |
| `merge` | nothing external |
| `sieve` | `l1_pipeline_serial` |

## Platforms

`kmer-diversity-sieve` builds for `linux-64` and `linux-aarch64`. `logan-walker`, and therefore
`disassembler`, are **linux-64 only**, because of GraphAligner:

- 1.0.17b has no `osx-arm64` build at all;
- both of its `osx-64` builds (`h66d0458_0`, `h8d12793_2`) depend on `protobuf 3.14.0`, which
  conda-forge ships for `osx-64` only up to Python 3.9, while `disassembler` needs Python 3.11
  or later. Linux solves only because of the protobuf-free build `hdcf5f25_1`.

An `osx-64` `logan-walker` would pass its own CI, since on its own it can take Python 3.9, and
still leave `disassembler` unsatisfiable on macOS. macOS returns once an equivalent
protobuf-free `osx-64` GraphAligner 1.0.17b build exists. The `kmer-diversity-sieve` recipe
skips macOS too, by choice: it is packaged for `disassembler`, which cannot be installed there.
Before enabling a platform, check that it solves:

```bash
conda create --dry-run --platform osx-64 -c conda-forge -c bioconda disassembler
```

## Pinned tools

- **GraphAligner 1.0.17b.** 1.0.19 and 1.0.20 drop the last query base of every alignment, and
  1.0.18 cannot be installed alongside Python 3.11 or later. The evidence and the conditions for
  revisiting the pin are in
  [`notes/graphaligner_end_clipping.md`](notes/graphaligner_end_clipping.md). The golden
  fixtures in `bench/golden/` were captured under 1.0.17b.
- **`logan-walker` 0.2.0 or later.** `disassembler walk` hands the walker a 0.2.0 command line
  (`--ref`, `--input`, `-o <FILE>`), which an older walker does not know.
- **`kmer-diversity-sieve` 0.3.0 or later.** `disassembler sieve` relies on flags added in
  0.3.0 (`--output`, `--dedup`, `--emit-by-record`, `--no-month-partition`) and on `--version`.
  An older binary ignores a flag it does not know, so it would run with its month partition on
  and its headers cut at 255 characters, and say nothing; that is why the floor is checked
  rather than assumed. The recipe overrides the Makefile's `-march=native`, so the packaged
  binary runs on any x86-64 machine.

Both floors are enforced at run time as well as by the recipe: `disassembler` runs
`logan-walker --version`, or the sieve binary's `--version`, before using it, and refuses
anything below `MIN_WALKER_VERSION` or `MIN_SIEVE_VERSION` (`src/disassembler/resolve.py`)
with exit 127. A sieve binary that does not answer `--version` is older than the floor. That
catches a stale conda environment, a `--walker-bin` or `--sieve-bin` pointed at an old build
and a hand-built binary on `PATH`, none of which a recipe floor constrains. Raise a constant
and its recipe floor together.

## Versions and tags

- `disassembler`'s version is `__version__` in `src/disassembler/__init__.py`; `disassembler
  --version` prints it.
- `logan-walker`'s version is in `walker/Cargo.toml`; `logan-walker --version` prints it, and
  `disassembler walk --version` prints both.
- The two have separate tag series, `v<version>` for `disassembler` and
  `logan-walker-v<version>` for the walker. The Bioconda recipes download those tags' tarballs.
- `kmer-diversity-sieve` is tagged `v<version>` in its own repository, and its recipe downloads
  that tag's tarball.
- `disassembler` depends on a minor version range of each binary:
  `logan-walker >=0.2.0,<0.3` and `kmer-diversity-sieve >=0.3.0,<0.4` for 0.2.0.
- **A tag is a release.** Tag only the commit that is the final release of a version: the
  recipes build from tags, and for two of the three packages a tag alone publishes (see step
  4). The in-repo version can read `0.2.0` before the tag exists, so a build from `main` is
  identified by its commit, not by its version string.

## Making a release

1. Set the version in `src/disassembler/__init__.py`, and in `walker/Cargo.toml` (and
   `walker/Cargo.lock`) if the walker changed. If the command line the walker or the sieve is
   given changed, raise `MIN_WALKER_VERSION` or `MIN_SIEVE_VERSION` in
   `src/disassembler/resolve.py` too.
2. Check that the `extern/kmer-diversity-sieve` submodule pin is a released tag at or above
   `MIN_SIEVE_VERSION` (`git ls-tree HEAD extern/kmer-diversity-sieve`). The from-source
   instructions build the sieve from that pin, and the wrapper refuses a binary below the
   floor, so a pin behind the floor leaves a source checkout without a working `sieve`.
3. Run the checks: `cargo clippy --all-targets --release -- -D warnings` and
   `cargo test --release` in `walker/`, the Python tests
   (`python -m unittest discover -s tests -t tests`), and the golden gate
   (`bench/check_golden.sh`, which needs GraphAligner 1.0.17b and network access). The gate also
   runs in CI on pushes to `main` and on release tags (`.github/workflows/golden.yml`); record
   the URL of a green run, because a local run leaves no record.
4. Tag the release commit `v<version>`, and `logan-walker-v<version>` if the walker changed.
   Update the Bioconda recipes. Bioconda's autobump bot opens a pull request for a new tag
   that changes only the version and checksum, and it merges unreviewed after three days if CI
   passes. The three recipes are set up differently:

   - `disassembler` has the bot switched off (`extra: autobump: enable: False`), because its
     run dependencies and its floors change between releases. Nothing is published until you
     open the recipe PR yourself.
   - `logan-walker` and `kmer-diversity-sieve` leave the bot on. A `logan-walker-v<version>`
     tag here, or a `v<version>` tag in the sieve's repository, is published by the bot without
     further action. That is right when only the source changed. If the recipe body has to
     change as well (a different GraphAligner pin, build flags, a renamed binary), open your own
     PR in the same sitting as the tag, before the bot's merges.

   Any edit to a recipe whose current build is already published needs a build number bump,
   even a comment-only edit; Bioconda's linter rejects it otherwise. For a recipe PR you write
   by hand, check every line, not just the version:

   - `version`, and the `sha256` of the **GitHub tag tarball** rather than a `git archive`:
     `curl -sL https://github.com/nekrut/disassembler/archive/refs/tags/<tag>.tar.gz | sha256sum`
   - build number: `0` for a version never published, **one higher** than the published build
     if that version already exists in the channel. It is not reset to 0.
   - `logan-walker >=<walker floor>,<next minor>` and
     `kmer-diversity-sieve >=<sieve floor>,<next minor>`, equal to the two constants in
     `resolve.py`
   - run dependencies equal to `pyproject.toml`'s `[project] dependencies`, plus the binaries
     the tools shell out to, and nothing else. For 0.2.0 that removes `mafft`, `fasttree` and
     `requests` from the 0.1.x recipe
   - the `test:` commands name subcommands that exist (`disassembler stratify --help`, and so
     on for `walk`, `tile`, `merge` and `sieve`); a 0.1.x subcommand now exits 2
   - the sieve package version the range resolves to is the tag the submodule pins
5. Bump `main` to the next development version (`__version__ = "<next>.dev0"`, and the walker's
   `Cargo.toml` if it moved), so builds from `main` stop claiming the released version.
6. Once the recipe PR has merged and the packages have built, verify what was published:
   `conda create --dry-run -c conda-forge -c bioconda disassembler=<version>` resolves the
   expected `logan-walker` and `kmer-diversity-sieve`, and the biocontainer carries them too.
   Read the image's `conda-meta` records rather than trusting a fresh solve, since the image is
   built by its own solve, which can race the channel index.
7. Update the version the Galaxy tools install (see [`galaxy.md`](galaxy.md)).
