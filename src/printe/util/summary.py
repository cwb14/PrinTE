"""Run several of this folder's tools in one Python process.

    python -m printe.util.summary stats_report --bed a.bed --out_prefix stat :: plot_category_bar

Each tool is named as in 'python -m printe.util.<tool>', followed by its arguments, with
'::' between one tool and the next. PrinTE ends every run this way: the tools take a second
or less of work each, and starting Python and loading the plotting library for every one of
them takes many times longer, above all on a cluster's shared file system.

A tool that fails does not stop the ones after it. The exit status is the number of tools
that failed.
"""

import importlib
import sys
import traceback


def split_steps(words):
    """[[tool, arg, ...], ...] from the command line's words, cut at each '::'."""
    steps, step = [], []
    for word in words:
        if word == "::":
            steps.append(step)
            step = []
        else:
            step.append(word)
    steps.append(step)
    return [step for step in steps if step]


def run_step(step):
    """Run one tool as its own command would. True when it succeeded."""
    name = step[0]
    argv = sys.argv
    sys.argv = [f"printe.util.{name}", *step[1:]]
    try:
        importlib.import_module(f"printe.util.{name}").main()
    except SystemExit as e:  # argparse, or the tool's own sys.exit
        if e.code not in (None, 0):
            if not isinstance(e.code, int):
                print(e.code, file=sys.stderr)
            return False
    except Exception:
        traceback.print_exc()
        return False
    finally:
        sys.argv = argv
        pyplot = sys.modules.get("matplotlib.pyplot")
        if pyplot is not None:
            pyplot.close("all")  # the next tool starts with no figure open
    return True


def main(argv=None):
    words = sys.argv[1:] if argv is None else argv
    if words[:1] in (["-h"], ["--help"]):
        print(__doc__.strip())
        return
    steps = split_steps(words)
    if not steps:
        sys.exit(__doc__.strip())
    failed = 0
    for step in steps:
        sys.stdout.flush()
        if not run_step(step):
            print(f"Error: {step[0]} failed.", file=sys.stderr)
            failed += 1
    sys.exit(failed)


if __name__ == "__main__":
    main()
