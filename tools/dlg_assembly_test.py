#!/usr/bin/env python3
"""Command-assembly test of the nwlsm dialogs: runs the PROGRAM command of a dialog in the real dialog engine (Stata -e, batch) after setting
controls, replaces the command by a stub that prints the string, and compares it with the expected command. The engine silently aborts a program
whose `if` condition it cannot evaluate; this test sees that. Usage:  python3 tools/dlg_assembly_test.py --nwcore <core dir> [--stata <StataBE>] [--work <dir>]
"""

import os
import re
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
STATA = "/Applications/Stata 17.0/StataBE.app/Contents/MacOS/StataBE"

# dialog -> [(case id, setup statements, expected command)]; the expected text is compared after collapsing blanks
CASES = {
    "nwlsmplot": [
        ("default", [], "nwlsmplot,"),
        ("name", ['call main.ed_name.setvalue "g1"'], "nwlsmplot, name(g1)"),
        ("export", ['call main.fi_exp.setvalue "g1.png"'], "nwlsmplot, export(g1.png)"),
        ("name and export", ['call main.ed_name.setvalue "g1"', 'call main.fi_exp.setvalue "g1.png"'], "nwlsmplot, export(g1.png) name(g1)"),
    ],
    "nwlsm_estat": [
        ("positions", [], "estat positions,"),
        ("mcmcdiag graph", ['call main.rb_dia.seton', "call main.cx_gr.seton", 'call main.ed_gnm.setvalue "gm"'], "estat mcmcdiag, graph name(gm)"),
        ("gof plot", ['call main.rb_gof.seton', "call main.cx_gplot.seton", 'call main.ed_gnm.setvalue "gg"'], "estat gof, plot name(gg)"),
        ("ppcheck graph", ['call main.rb_ppc.seton', "call main.cx_gr.seton", 'call main.ed_gnm.setvalue "gp"'], "estat ppcheck, graph name(gp)"),
        ("influence graph", ['call main.rb_inf.seton', "call main.cx_gr.seton", 'call main.ed_gnm.setvalue "gi"'], "estat influence, graph name(gi)"),
        ("name without graph is dropped", ['call main.rb_dia.seton', 'call main.ed_gnm.setvalue "gm"'], "estat mcmcdiag,"),
    ],
    "nwame": [
        ("family and r", ['call main.cb_net.setvalue "n1"', 'call main.cb_fam.setvalue "bin"', "call main.sp_r.setvalue 2"], "nwame n1, family(bin) r(2)"),
        ("symmetric and covariates", ['call main.cb_net.setvalue "n1"', 'call main.cb_fam.setvalue "nrm"', "call main.cx_sym.seton", 'call main.vl_rc.setvalue "x1 x2"', 'call main.ed_ec.setvalue "ec1"'],
         "nwame n1, family(nrm) symmetric rowcov(x1 x2) edgecov(ec1)"),
        ("replicated networks", ['call main.cb_net.setvalue "n1"', 'call main.ed_more.setvalue "n2 n3"', 'call main.cb_fam.setvalue "poi"', 'call main.ed_tv.setvalue "tv"', "call main.sp_ns.setvalue 2000", 'call main.ed_seed.setvalue "5"'],
         "nwame n1 n2 n3, family(poi) tvedgecov(tv) nscan(2000) seed(5)"),
    ],
    "nwlsmhier": [
        ("default", ['call main.ed_net.setvalue "a b c"', 'call main.vl_grp.setvalue "g"', 'call main.vl_inf.setvalue "y ylag x"'], "nwlsmhier a b c, group(g) influence(y ylag x)"),
        ("options", ['call main.ed_net.setvalue "a b"', 'call main.vl_grp.setvalue "g"', 'call main.vl_inf.setvalue "y ylag"', "call main.sp_nb.setvalue 8", 'call main.ed_ta.setvalue "2"', 'call main.ed_tb.setvalue "1"', 'call main.ed_hs.setvalue "3"'],
         "nwlsmhier a b, group(g) influence(y ylag) neighbors(8) hseed(3) tauprior(2 1)"),
    ],
    "nwlsmselect": [
        ("graph", ["call main.cx_gr.seton"], "nwlsmselect , clusters(0 2 3 4) graph"),
        ("graph name and options", ["call main.cx_gr.seton", 'call main.ed_gn.setvalue "gs"', 'call main.ed_go.setvalue "xlabel(none)"'],
         "nwlsmselect , clusters(0 2 3 4) graph gname(gs) gopts(xlabel(none))"),
    ],
}


def build(dlgname, setup, outdir):
    s = open(os.path.join(ROOT, dlgname + ".dlg"), encoding="utf-8").read()
    i = s.index("PROGRAM command\nBEGIN\n")
    j = s.index("\nEND", i)
    body = s[i + len("PROGRAM command\nBEGIN\n"):j].rstrip("\n")
    body = re.sub(r"(?m)^(\s*)stata\s*$", r"\1stata hidden immediate", body)
    assert "stata hidden immediate" in body, dlgname + ": PROGRAM command has no stata statement"
    run = "PROGRAM zzrun\nBEGIN\n" + "".join("\t%s\n" % x for x in setup) + '\tput "nwdlgcap "\n' + body + "\nEND\n\n"
    if "SCRIPT POSTINIT\nBEGIN\n" in s:
        s = s.replace("SCRIPT POSTINIT\nBEGIN\n", "SCRIPT POSTINIT\nBEGIN\n\tprogram zzrun\n", 1)
    else:
        k = s.index("\nDIALOG ") + 1
        s = s[:k] + "SCRIPT POSTINIT\nBEGIN\n\tprogram zzrun\nEND\n\n" + s[k:]
    s = s.replace("PROGRAM command\nBEGIN", "PROGRAM command_orig\nBEGIN", 1)
    os.makedirs(outdir, exist_ok=True)
    open(os.path.join(outdir, dlgname + ".dlg"), "w", encoding="utf-8").write(s + "\n" + run)


def main(argv):
    nwcore = None
    work = None
    stata = STATA
    i = 0
    while i < len(argv):
        if argv[i] == "--nwcore":
            nwcore = argv[i + 1]; i += 1
        elif argv[i] == "--work":
            work = argv[i + 1]; i += 1
        elif argv[i] == "--stata":
            stata = argv[i + 1]; i += 1
        i += 1
    if not nwcore:
        print("usage: cmd_assembly_test.py --nwcore <core dir> [--work <dir>] [--stata <StataBE>]")
        return 2
    work = work or tempfile.mkdtemp(prefix="dlg_cmdasm_")
    os.makedirs(os.path.join(work, "plus"), exist_ok=True)
    os.makedirs(os.path.join(work, "stub"), exist_ok=True)
    open(os.path.join(work, "stub", "nwdlgcap.ado"), "w").write('program nwdlgcap\n\tdi "CAP|$CASE|`0\'"\nend\n')
    pkg_lib = os.path.join(ROOT, "lib")
    bad = 0
    todo = [d for d in CASES if os.path.exists(os.path.join(ROOT, d + ".dlg"))]
    do = ["capture program drop nwinstall", "clear all", "set linesize 250", 'sysdir set PLUS "%s/plus"' % work,
          'adopath ++ "%s"' % nwcore, 'adopath ++ "%s/lib"' % nwcore, 'adopath ++ "%s"' % ROOT, 'adopath ++ "%s"' % pkg_lib,
          'adopath ++ "%s/stub"' % work, "nwclear",
          "nwrandom 8, prob(.3) name(w1)", "nwrandom 8, prob(.3) name(w2)", "nwrandom 8, prob(.3) name(w3)"]
    # a minimal fit is not needed: the stub replaces the command
    ids = []
    for d in todo:
        for k, (cid, setup, exp) in enumerate(CASES[d]):
            dd = os.path.join(work, "t_%s_%d" % (d, k))
            build(d, setup, dd)
            ids.append((d, cid, exp))
            do += ['global CASE "%s|%s"' % (d, cid), 'adopath ++ "%s"' % dd, "discard", "capture noisily db %s" % d]
    open(os.path.join(work, "run.do"), "w").write("\n".join(do) + "\n")
    subprocess.run(["perl", "-e", "alarm 600; exec @ARGV", stata, "-e", "do", "run.do"], cwd=work,
                   stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    log = open(os.path.join(work, "run.log"), encoding="utf-8", errors="replace").read() if os.path.exists(os.path.join(work, "run.log")) else ""
    got = {}
    for m in re.finditer(r"^CAP\|([^|]*)\|([^|]*)\|(.*)$", log, re.M):
        got[(m.group(1), m.group(2))] = " ".join(m.group(3).split())
    for d, cid, exp in ids:
        g = got.get((d, cid))
        if g is None:
            print("FAIL %-18s %-20s no command was built (the engine aborted silently?)" % (d, cid)); bad += 1
        elif g != exp:
            print("FAIL %-18s %-20s got %r, expected %r" % (d, cid, g, exp)); bad += 1
        else:
            print("ok   %-18s %-20s %s" % (d, cid, g))
    print("%d case(s), %d failed" % (len(ids), bad))
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
