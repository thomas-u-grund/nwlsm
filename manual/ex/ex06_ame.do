* nwame and nwlsmhier on simulated data with known parameters
clear all
set linesize 90
set scheme s1network
mata:
n = 40; rseed(20261206)
x = rnormal(n, 1, 0, 1)
a = rnormal(n, 1, 0, 0.6); b = rnormal(n, 1, 0, 0.5)
U = rnormal(n, 1, 0, 0.8); V = rnormal(n, 1, 0, 0.8)
rho = 0.4
c = (sqrt(1 + rho) + sqrt(1 - rho)) / 2; d = (sqrt(1 + rho) - sqrt(1 - rho)) / 2
base = -0.5 :+ 0.6 * x * J(1, n, 1) :+ a * J(1, n, 1) :+ J(n, 1, 1) * b' :+ U * V'
e = rnormal(n, n, 0, 1)
A = (base :+ (c * e + d * e') :> 0)
_diag(A, .)
st_matrix("A1", A)
// two more networks of the same actors (new dyad errors)
e = rnormal(n, n, 0, 1)
A = (base :+ (c * e + d * e') :> 0)
_diag(A, .)
st_matrix("A2", A)
e = rnormal(n, n, 0, 1)
A = (base :+ (c * e + d * e') :> 0)
_diag(A, .)
st_matrix("A3", A)
// a symmetric network, and a count network
S = rnormal(n, n, 0, 1)
S = 0.5 * (S + S')
Zs = -0.3 :+ 0.5 * (x * J(1, n, 1) + J(n, 1, 1) * x') :+ a * J(1, n, 1) + J(n, 1, 1) * a' :+ 0.8 * S
As = (Zs :> 0)
As = uppertriangle(As, 0) + uppertriangle(As, 0)'
_diag(As, .)
st_matrix("AS", As)
Pc = J(n, n, .)
Zc = 0.2 :+ 0.5 * x * J(1, n, 1) :+ a * J(1, n, 1) :+ J(n, 1, 1) * b' :+ 0.5 * (c * rnormal(n, n, 0, 1))
for (i = 1; i <= n; i++) for (j = 1; j <= n; j++) if (i != j) Pc[i, j] = rpoisson(1, 1, exp(Zc[i, j]))
st_matrix("AP", Pc)
st_matrix("XX", x)
end
foreach m in A1 A2 A3 AS AP {
    clear
    svmat double `m'
    local nm = cond("`m'" == "AS", "sym", cond("`m'" == "AP", "cnt", "ame" + substr("`m'", 2, 1)))
    local ty = cond("`m'" == "AS", "undirected", "directed") + cond("`m'" == "AP", " valued", "")
    forvalues j = 1/40 {
        rename `m'`j' v`j'
    }
    nwset v1-v40, name(`nm') `ty'
}
clear
svmat double XX
rename XX1 x
log using out/ame_sim.txt, text replace
nwsummarize ame1
nwsummarize cnt
summarize x
log close
log using out/ame_fit.txt, text replace
nwame ame1, family(bin) r(1) rowcov(x) colcov(x) seed(3)
log close
log using out/ame_sym.txt, text replace
nwame sym, family(bin) symmetric rowcov(x) seed(3)
log close
log using out/ame_rep.txt, text replace
nwame ame1 ame2 ame3, family(bin) r(1) rowcov(x) colcov(x) seed(3)
log close
log using out/ame_poi.txt, text replace
nwame cnt, family(poi) rowcov(x) colcov(x) seed(3)
log close
* the hierarchical influence model: four networks of 40 actors whose influence effects differ around 0.6
clear
mata:
n = 40; rseed(20261207)
b2s = (0.3, 0.5, 0.7, 0.9)
Yall = J(0, 3, .)
for (g = 1; g <= 4; g++) {
    Z = rnormal(n, 2, 0, 1.5)
    D = J(n, n, 0)
    for (i = 1; i <= n; i++) for (j = 1; j <= n; j++) D[i, j] = sqrt(sum((Z[i, .] - Z[j, .]):^2))
    A = (runiform(n, n) :< invlogit(1.5 :- D))
    _diag(A, 0)
    ylag = rnormal(n, 1, 0, 1)
    xx = rnormal(n, 1, 0, 1)
    W = J(n, n, 0)
    for (k = 1; k <= n; k++) {
        o = order(D[k, .]', 1)
        o = select(o, o :!= k)
        o = o[1..8]
        w = 1 :/ D[k, o]'
        W[k, o] = (w / sum(w))'
    }
    y = 0.5 :+ 0.6 * ylag :- 0.4 * xx :+ b2s[g] * (W * ylag) :+ rnormal(n, 1, 0, 0.5)
    st_matrix("H" + strofreal(g), A)
    Yall = Yall \ (y, ylag, xx)
}
st_matrix("YY", Yall)
end
forvalues g = 1/4 {
    clear
    svmat double H`g'
    forvalues j = 1/40 {
        rename H`g'`j' v`j'
    }
    nwset v1-v40, name(h`g') directed
}
clear
svmat double YY
rename YY1 y
rename YY2 ylag
rename YY3 x
generate g = ceil(_n / 40)
log using out/ame_hier.txt, text replace
nwlsmhier h1 h2 h3 h4, group(g) influence(y ylag x) neighbors(8) dim(2) nsample(1500) burnin(3000) seed(11) hseed(5)
matrix list e(beta_unpooled), format(%9.3f)
matrix list e(beta_hier), format(%9.3f)
log close
