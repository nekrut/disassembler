"""The help, usage and error layout shared by the five tools.

`walk` prints its help from the walker binary (`USAGE` in walker/src/main.rs), which follows
the same layout; tests/test_help.py holds the two together.
"""

from __future__ import annotations

import argparse
import re
import sys
import textwrap

from disassembler import __version__

WIDTH = 95
COLUMN = 34   # where an option's description starts

SYNOPSIS = {
    "stratify": "--input <FILE> -o <FILE> [OPTIONS]",
    "walk": "--ref <FASTA> (--input <FILE> | -a <ACC>) -o <FILE> [OPTIONS]",
    "tile": "--ref <FASTA> (--input <FILE> | -d <ID>) -o <FILE> [OPTIONS]",
    "merge": "--input <FILE>... -o <FILE> [OPTIONS]",
    "sieve": "--input <FILE> -o <FILE> [OPTIONS]",
}

# One wording per exit code, whichever tool returns it.
EXITS = {
    "0": "success",
    "1": "the run failed, or its output is empty and --allow-empty was not given",
    "2": "the command line could not be understood",
    "3": "every accession failed with an error",
    "4": "the output was written, but at least one accession failed with an error",
    "75": "the input is not ready yet; try again later",
    "127": "a required program is missing or too old",
    "128+N": "an external program was killed by signal N",
}
TOOL_EXITS = {
    "stratify": ("0", "1", "2"),
    "walk": ("0", "1", "2", "3", "4", "127"),
    "tile": ("0", "1", "2", "75"),
    "merge": ("0", "1", "2"),
    "sieve": ("0", "1", "2", "127", "128+N"),
}

ON_REQUEST = ("Each of the following is written only when asked for. Give the flag alone to "
              "write to the name shown, derived from -o by replacing its final extension, or "
              "give it a path (--flag <FILE> or --flag=<FILE>).")
ON_REQUEST_ONE = ON_REQUEST.replace("Each of the following", "The following")

# Flags that mean the same thing in `walk` and `tile` read the same in both.
SHARED = {
    "--ref": "Reference CDS (FASTA)",
    "--output": "The alignment (FASTA): the reference row, then each distinct clean row "
                "with the number of accessions carrying it",
    "--accession-table": "One line per accession, whatever became of it",
    "--per-accession": "The alignment before collapsing: the reference row, then one row per "
                       "clean accession",
    "--flagged": "The rows the clean rules kept out of the alignment, each labelled with why",
    "--genetic-code": "NCBI genetic code of the reference, for translation and the stop rule "
                      "[default: 11]",
    "--non-coding": "The reference is not a CDS: no frame rule and no stop rule. A length "
                    "that is not a multiple of 3 implies it",
    "--max-internal-stops": "Premature stops a row may carry and still be in the alignment "
                            "[default: 0]",
    "--allow-frameshifts": "Keep a row whose reading frame stays shifted for 30 bases or "
                           "more, instead of flagging it",
    "--require-full-length": "Require every reference position to be covered for a "
                             "full-length row",
    "--allow-empty": "Exit 0 when the alignment is empty. Errors are never forgiven",
    "--no-merge": "Leave the alignment uncollapsed: -o holds the reference row, then one row "
                  "per clean accession, for disassembler merge",
    "--no-summary": "Do not write the summary",
}


# Never split across lines: a placeholder, `[default:` from its value, a flag from its
# placeholder.
_WHOLE = re.compile(r"<[^<>]*>|\[default: \S+|(?<![\w-])--?[\w-]+ <")


def _wrap(text: str, width: int) -> list:
    held = _WHOLE.sub(lambda m: m.group().replace(" ", "\0"), text)
    lines = textwrap.wrap(held, width, break_long_words=False, break_on_hyphens=False)
    return [ln.replace("\0", " ") for ln in lines]


def entry(head: str, text: str) -> list:
    """One option: its flags, then the description from `COLUMN` on."""
    lines = _wrap(text, WIDTH - COLUMN) or [""]
    pad = " " * COLUMN
    if len(head) + 2 <= COLUMN:
        return [f"{head:<{COLUMN}}{lines[0]}".rstrip(), *(pad + ln for ln in lines[1:])]
    return [head, *(pad + ln for ln in lines)]


def flag_head(short, long, value: str = "") -> str:
    """`    -o, --output <FILE>`, or `        --flagged [<FILE>]` with no short form."""
    name = f"{short}, {long}" if short and long else (short or f"    {long}")
    return f"    {name} {value}".rstrip()


def usage(tool: str) -> str:
    """The usage block. `tool` is a subcommand name, or empty for the dispatcher."""
    if not tool:
        return "USAGE:\n    disassembler <COMMAND> [OPTIONS]\n"
    return f"USAGE:\n    disassembler {tool} {SYNOPSIS[tool]}\n"


def exit_status(tool: str) -> list:
    out = ["EXIT STATUS:"]
    for code in TOOL_EXITS[tool]:
        first, *rest = _wrap(EXITS[code], WIDTH - 11)
        out += [f"    {code:<7}{first}", *(" " * 11 + ln for ln in rest)]
    return out


def describe(e) -> str:
    """An error as one clause: `<file>: <reason>` for a failed file operation."""
    if isinstance(e, OSError) and e.filename and e.strerror:
        return f"{e.filename}: {e.strerror}"
    return str(e)


def fail(tool: str, msg, code: int = 1) -> int:
    """Report a failed run on stderr and return its exit code. A usage error (2) is shown
    under the usage line, as the parser shows its own."""
    prog = f"disassembler {tool}".rstrip()
    msg = describe(msg)
    if code == 2:
        sys.stderr.write(f"{usage(tool)}\n{prog}: error: {msg}\n"
                         f"Run '{prog} --help' for the options.\n")
    else:
        print(f"{prog}: error: {msg}", file=sys.stderr)
    return code


def walk_block() -> list:
    """What `disassembler walk` adds to the walker's own options."""
    note = ("Through disassembler, --input also takes a LexicMap table, a kmindex JSON (one "
            "file, shard files or a directory of them) or any tab-separated table with an "
            "accession column, recognised by content; '-' reads stdin. The accessions are "
            "walked highest score first.")
    return [
        *("  " + ln for ln in _wrap(note, WIDTH - 2)),
        "",
        *entry(flag_head(None, "--walker-bin", "<PATH>"),
               "The logan-walker executable [default: $DISASSEMBLER_WALKER_BIN, then PATH, "
               "then this checkout]"),
    ]


class Parser(argparse.ArgumentParser):
    """An ArgumentParser that prints the suite's layout instead of argparse's own.

    Sections are argument groups, titled in upper case; a group with no title prints only
    its description, as a note inside the section above it. Of a flag's spellings the first
    short and the first long one are shown, so an alias added after them still parses and
    stays out of the help. Every value-taking flag names its own placeholder.
    """

    def __init__(self, *args, tool: str = "", **kw):
        kw["add_help"] = False
        super().__init__(*args, **kw)
        self.tool = tool
        self.add_argument("-h", "--help", action="help", help="Print this help")
        self.add_argument("-V", "--version", action="version",
                          version=f"{self.prog} {__version__}", help="Print version")

    @staticmethod
    def _spellings(action) -> tuple:
        shorts = [s for s in action.option_strings if not s.startswith("--")]
        longs = [s for s in action.option_strings if s.startswith("--")]
        return (shorts[0] if shorts else None, longs[0] if longs else None)

    def _entry(self, action) -> list:
        value = ""
        if action.nargs != 0:
            value = f"[{action.metavar}]" if action.nargs == "?" else str(action.metavar)
        text = (action.help or "") % dict(vars(action), prog=self.prog)
        return entry(flag_head(*self._spellings(action), value), text)

    def format_usage(self) -> str:
        return usage(self.tool)

    def format_help(self) -> str:
        out = [self.prog, ""]
        if self.description:
            out += [*_wrap(self.description, WIDTH), ""]
        out += [*usage(self.tool).splitlines(), ""]
        meta = []
        for group in self._action_groups:
            lines = []
            for action in group._group_actions:
                if isinstance(action, (argparse._HelpAction, argparse._VersionAction)):
                    meta += self._entry(action)
                elif isinstance(action, argparse._SubParsersAction):
                    out.append("COMMANDS:")
                    for choice in action._choices_actions:
                        lines += entry(f"    {choice.dest}", choice.help or "")
                elif action.help is not argparse.SUPPRESS:
                    lines += self._entry(action)
            if not lines and not group.description:
                continue
            custom = group not in (self._positionals, self._optionals)
            if custom and group.title:
                out.append(f"{group.title.upper()}:")
            elif not custom and not isinstance(group._group_actions[0],
                                               argparse._SubParsersAction):
                out.append("OPTIONS:")
            if group.description:
                out += [*("  " + ln for ln in _wrap(group.description, WIDTH - 2)), ""]
            out += [*lines, ""]
        out += [*meta, ""]
        if self.tool:
            out += exit_status(self.tool)
        elif self.epilog:
            out += _wrap(self.epilog, WIDTH)
        return "\n".join(out).rstrip("\n") + "\n"

    def error(self, message):
        # argparse names a flag by every spelling it has; show the two the help shows.
        for action in self._actions:
            if len(action.option_strings) > 1:
                shown = "/".join(s for s in self._spellings(action) if s)
                message = message.replace("/".join(action.option_strings), shown)
        sys.exit(fail(self.tool, message, 2))
