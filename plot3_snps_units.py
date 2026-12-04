#!/usr/bin/env python3
"""
Track plot de SNPs nas unidades repetitivas 5S-I, 5S-II, U1, U2 e U4.
Mesmo estilo do plot_multigene_units.py: uma linha por unidade (gene + espacador)
com cada SNP desenhado como um risco preto na sua posicao.
Use --labels para escrever a troca e a posicao (ex.: C>A 106) acima do risco.

ENTRADA
  --snp UNIDADE=arquivo.tsv   (repetir para cada classe)
        TSV de variantes exportado do Geneious (colunas: Name, Type, Minimum,
        Maximum, Length, Change, Coverage, Polymorphism Type, Variant Frequency,
        Variant P-Value). As linhas que NAO sao "Polymorphism" (ex.: CDS) viram
        a trilha do gene quando nao ha features.tsv.
  --features features.tsv     (opcional) o mesmo features.tsv do
        blast_to_features.py -> usa o tamanho real do monomero e a posicao dos
        genes. Sem ele, o tamanho = maior coordenada vista (use --length).

USO
  python3 plot_snps_units.py \
      5s1_annot_snp_fride.tsv 5s2_annot_fride.tsv u1_annot_fride.tsv \
      u2_annot_fride.tsv u4_annot_fride.tsv \
      --features features.tsv --species L_friderici --labels -o figuras/

  # so a classe I, sem features.tsv, monomero de 350 pb:
  python3 plot_snps_units.py --snp 5S-I=5s1annot.tsv --length 5S-I=350

OPCOES
  --species NOME      especie do features.tsv a usar (se houver mais de uma)
  --length U=pb       forca o tamanho do monomero (ex.: 5S-I=350)
  --min_freq X        ignora SNPs com frequencia < X (%)
  --all_polymorphisms inclui indels etc. (padrao: so SNPs)
  --xmax PB           fixa a largura do eixo (mesma escala em figuras separadas)
  --labels            escreve troca e posicao acima de cada risco
  --separate          so as figuras individuais (mesma escala em pb)
  --joint             so a figura unica com todas as unidades empilhadas
  --both              gera a figura junta e tambem uma por classe
  --free              cada linha usa a largura toda (escala propria)
  --name NOME         prefixo do arquivo de saida (padrao: snps_units)
  -o, --out PASTA     pasta de saida (padrao: figuras)
"""
import argparse
import csv
import os
import re
import sys
from collections import defaultdict

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator

SPECIES_ALIASES = {
    "megaleporinus macrocephalus": "M_macrocephalus", "m_macrocephalus": "M_macrocephalus",
    "macrocephalus": "M_macrocephalus",
    "megaleporinus elongatus": "M_elongatus", "m_elongatus": "M_elongatus",
    "elongatus": "M_elongatus",
    "leporinus friderici": "L_friderici", "l_friderici": "L_friderici",
    "friderici": "L_friderici",
}
FEATURE_COLORS = {
    "5S": "#2ca02c", "U1": "#e377c2", "U2": "#d62728", "U4": "#e040fb",
    "U5": "#111111", "U6": "#9acd32", "18S": "#e41a1c", "5.8S": "#e41a1c",
    "28S": "#e41a1c",
}
DEFAULT_COLOR = "#888888"
NAME_Y = 0.42  # altura do nome do gene (acima dos riscos de SNP)
SNP_LW = 1.1  # espessura do risco do SNP (aumente/diminua aqui)
DARK = {"#111111", "#d62728", "#e41a1c", "#2ca02c"}
# unidade no nome do arquivo: 5s1*, 5s2*, 5s-ii*, u1*, u2*, u4* ...
UNIT_IN_NAME = re.compile(r"(?<![a-z0-9])(5s[-_]?(?:1|2|ii|i)(?![0-9])|u\d+)")
SNP_COLORS = {"transition": "#1f77b4", "transversion": "#ff7f0e", "other": "#7f7f7f"}


# ----------------------------------------------------------------- leitura
def canon_species(raw):
    return SPECIES_ALIASES.get(raw.strip().lower(), raw.strip())


def canon_unit(raw):
    u = raw.strip()
    low = u.lower()
    if re.match(r"^5s[-_]?(1|i)$", low):
        return "5S-I"
    if re.match(r"^5s[-_]?(2|ii)$", low):
        return "5S-II"
    if re.match(r"^u\d+$", low):
        return low.upper()          # u1 -> U1, u2 -> U2, u4 -> U4
    return u


def load_features(path):
    """Le o features.tsv do blast_to_features.py -> {(especie, unidade): {...}}"""
    data = defaultdict(lambda: {"length": None, "features": []})
    with open(path, newline="") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            sp = canon_species(row["Species"])
            unit = canon_unit(row["Unit"])
            feat = row["Feature"].strip()
            start, end = int(row["Start"]), int(row["End"])
            d = data[(sp, unit)]
            if feat.lower() == "unit":
                d["length"] = max(start, end)
            else:
                strand = (row.get("Strand") or "+").strip() or "+"
                d["features"].append((feat, min(start, end), max(start, end), strand))
    for d in data.values():
        if d["length"] is None:
            d["length"] = max((e for _, _, e, _ in d["features"]), default=1)
    return data


def num(s):
    s = (s or "").strip().replace("%", "").replace(",", ".")
    try:
        return float(s)
    except ValueError:
        return None


def read_annot(path, all_poly=False):
    """TSV de variantes (Geneious) -> (features_do_gene, snps)."""
    feats, snps = [], []
    with open(path, newline="", encoding="utf-8-sig") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            typ = (row.get("Type") or "").strip()
            lo, hi = num(row.get("Minimum")), num(row.get("Maximum"))
            if lo is None or hi is None:
                continue
            lo, hi = int(lo), int(hi)
            if typ.lower() != "polymorphism":
                name = re.split(r"[\s_|]", (row.get("Name") or "").strip())[0] or typ
                feats.append((name, min(lo, hi), max(lo, hi), "+"))
                continue
            ptype = (row.get("Polymorphism Type") or "").strip().lower()
            if not all_poly and not ptype.startswith("snp"):
                continue
            kind = ("transition" if "transition" in ptype else
                    "transversion" if "transversion" in ptype else "other")
            freq = num(row.get("Variant Frequency"))
            if freq is None:
                print(f"[aviso] SNP em {lo} sem frequencia em {os.path.basename(path)}; ignorado.")
                continue
            change = re.sub(r"\s*->\s*", ">", (row.get("Change") or "").strip())
            snps.append({"start": lo, "end": hi, "change": change, "kind": kind,
                         "freq": freq, "cov": num(row.get("Coverage")),
                         "p": num(row.get("Variant P-Value (approximate)"))})
    return feats, sorted(snps, key=lambda s: s["start"])


# ----------------------------------------------------------------- desenho
def draw_feature(ax, name, start, end, strand, total_len):
    color = FEATURE_COLORS.get(name, DEFAULT_COLOR)
    h = 0.5
    width = max(end - start, 1)
    tip = min(width * 0.25, total_len * 0.012)
    if strand == "-":
        pts = [(end, -h/2), (start + tip, -h/2), (start, 0), (start + tip, h/2), (end, h/2)]
    else:
        pts = [(start, -h/2), (end - tip, -h/2), (end, 0), (end - tip, h/2), (start, h/2)]
    ax.add_patch(mpatches.Polygon(pts, closed=True, facecolor=color,
                                  edgecolor="none", zorder=3))
    # nome sempre acima do gene e acima dos riscos de SNP (que vao ate y=0.36)
    ax.text((start + end) / 2, NAME_Y, name, ha="center", va="bottom", fontsize=8,
            color="black" if color == "#111111" else color, zorder=8)


def draw_gene_track(ax, entry, label, xmax):
    length = entry["length"]
    ax.plot([1, length], [0, 0], color="black", linewidth=1.5, zorder=1)
    for name, s, e, strand in sorted(entry["features"], key=lambda x: x[1]):
        draw_feature(ax, name, s, e, strand, xmax)
    ax.set_xlim(1 - xmax * 0.01, xmax * 1.01)
    ax.set_ylim(-0.6, 1.0)
    ax.set_yticks([])
    ax.xaxis.set_ticks_position("top")
    ticks = [t for t in MaxNLocator(nbins=14, integer=True).tick_values(0, xmax)
             if 0 <= t <= length]
    ax.set_xticks(ticks)
    ax.tick_params(axis="x", labelsize=6, length=2, pad=1)
    for side in ("right", "left", "bottom"):
        ax.spines[side].set_visible(False)
    ax.spines["top"].set_linewidth(0.6)
    ax.spines["top"].set_bounds(1, length)
    ax.set_ylabel(label, rotation=0, ha="right", va="center", fontsize=10)
    ax.text(length, -0.42, f"{length} bp", ha="right", va="top", fontsize=6,
            color="#555555")


def draw_snps(ax, snps, xmax, labels=False, features=()):
    """SNPs como riscos pretos sobre a linha do gene/espacador."""
    for s in snps:
        x = (s["start"] + s["end"]) / 2
        ax.vlines(x, -0.36, 0.36, color="black", linewidth=SNP_LW, zorder=6)
        if labels:
            y = NAME_Y
            for name, fs, fe, _ in features:      # evita o nome do gene
                half = len(name) * 0.0035 * xmax + xmax * 0.004
                if abs(x - (fs + fe) / 2) <= half:
                    y = NAME_Y + 0.28
            ax.text(x, y, f"{s['change']} {s['start']}", rotation=90, ha="center",
                    va="bottom", fontsize=6, color="black", zorder=6)


def add_legend(fig, feats):
    handles = [mpatches.Patch(facecolor=FEATURE_COLORS.get(n, DEFAULT_COLOR),
                              edgecolor="none", label=n) for n in sorted(feats)]
    handles.append(Line2D([0], [0], color="black", linewidth=SNP_LW, label="SNP"))
    fig.legend(handles=handles, loc="upper center", ncol=min(len(handles), 8),
               bbox_to_anchor=(0.5, 1.10), fontsize=8, frameon=False)


def plot_figure(entries, out_dir, name, free=False, title=None, labels=False,
                xmax_fixed=None):
    """entries: lista de dicts {unit, entry, snps}; uma linha por unidade"""
    xmax_all = max([e["entry"]["length"] for e in entries] + [xmax_fixed or 0])
    n = len(entries)
    fig, axes = plt.subplots(n, 1, figsize=(12, (1.5 if labels else 1.1) * n + 0.8),
                             squeeze=False)
    feats = set()
    for ax, e in zip([a[0] for a in axes], entries):
        xmax = e["entry"]["length"] if free else xmax_all
        feats.update(f[0] for f in e["entry"]["features"])
        draw_gene_track(ax, e["entry"], e["unit"], xmax)
        draw_snps(ax, e["snps"], xmax, labels, e["entry"]["features"])
        if labels:
            ax.set_ylim(-0.6, 1.8)
    add_legend(fig, feats)
    if title:
        fig.suptitle(title, fontsize=13, style="italic", y=1.08)
    fig.tight_layout()
    os.makedirs(out_dir, exist_ok=True)
    png = os.path.join(out_dir, name + ".png")
    fig.savefig(png, dpi=200, bbox_inches="tight")
    fig.savefig(os.path.join(out_dir, name + ".svg"), bbox_inches="tight")
    plt.close(fig)
    print(f" -> {png}")


# ----------------------------------------------------------------- main
def split_kv(txt, what):
    if "=" not in txt:
        sys.exit(f"[erro] {what} deve ser no formato UNIDADE=valor (recebi: {txt})")
    k, v = txt.split("=", 1)
    return canon_unit(k), v


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("files", nargs="*", metavar="arquivo.tsv",
                    help="TSV(s) de variantes; a unidade e detectada pelo nome "
                         "(5s1* -> 5S-I, 5s2* -> 5S-II, u1* -> U1, u2* -> U2, u4* -> U4)")
    ap.add_argument("-s", "--snp", action="append", default=[],
                    metavar="UNIDADE=arquivo.tsv")
    ap.add_argument("-f", "--features", help="features.tsv do blast_to_features.py")
    ap.add_argument("--species", help="especie do features.tsv (ex.: L_friderici)")
    ap.add_argument("--length", action="append", default=[], metavar="UNIDADE=pb")
    ap.add_argument("--min_freq", type=float, default=0.0)
    ap.add_argument("--all_polymorphisms", action="store_true")
    ap.add_argument("--xmax", type=int, default=None,
                    help="largura do eixo em pb; use o mesmo valor em figuras separadas "
                         "para manter a mesma escala (ex.: --xmax 1202)")
    ap.add_argument("--labels", action="store_true",
                    help="escreve troca e posicao (ex.: C>A 106) acima de cada risco")
    ap.add_argument("--separate", action="store_true",
                    help="so as figuras individuais (uma por unidade, mesma escala em pb)")
    ap.add_argument("--joint", action="store_true",
                    help="so a figura unica com todas as unidades empilhadas")
    ap.add_argument("--both", action="store_true",
                    help="gera a figura junta E uma figura por classe")
    ap.add_argument("--free", action="store_true")
    ap.add_argument("--name", default="snps_units")
    ap.add_argument("-o", "--out", default="figuras")
    a = ap.parse_args()

    for fpath in a.files:
        m = UNIT_IN_NAME.search(os.path.basename(fpath).lower())
        if not m:
            sys.exit(f"[erro] nao consegui descobrir a unidade de {fpath}; "
                     f"use --snp UNIDADE={fpath} (ex.: --snp U1={fpath}).")
        a.snp.append(f"{canon_unit(m.group(1))}={fpath}")
    if not a.snp:
        sys.exit("[erro] passe ao menos um TSV de variantes (ou --snp UNIDADE=arquivo).")
    a.snp.sort(key=lambda t: canon_unit(t.split("=", 1)[0]))

    lengths = {}
    for t in a.length:
        u, v = split_kv(t, "--length")
        lengths[u] = int(v)
    data = load_features(a.features) if a.features else {}
    species_found = set()

    entries = []
    for spec in a.snp:
        unit, path = split_kv(spec, "--snp")
        gfeats, snps = read_annot(path, a.all_polymorphisms)
        snps = [s for s in snps if s["freq"] >= a.min_freq]

        # trilha do gene: features.tsv tem prioridade, senao usa o CDS do TSV
        entry = None
        if data:
            cands = [k for k in data if k[1] == unit]
            if a.species:
                cands = [k for k in cands if k[0] == canon_species(a.species)]
            if len(cands) > 1:
                sys.exit(f"[erro] {unit} existe em varias especies "
                         f"({', '.join(k[0] for k in cands)}); use --species.")
            if cands:
                entry = dict(data[cands[0]])
                species_found.add(cands[0][0])
            else:
                print(f"[aviso] {unit} nao esta no features.tsv; usando o CDS de {path}.")
        if entry is None:
            entry = {"features": gfeats,
                     "length": max([e for _, _, e, _ in gfeats] +
                                   [s["end"] for s in snps] + [1])}
            if unit not in lengths:
                print(f"[aviso] tamanho do monomero {unit} desconhecido; usando {entry['length']} pb "
                      f"(maior coordenada). Passe --length {unit}=pb ou --features.")
        if unit in lengths:
            entry["length"] = lengths[unit]
        entry["length"] = max(entry["length"], max((s["end"] for s in snps), default=1))

        print(f"\n{unit}: {len(snps)} SNPs ({path})")
        for s in snps:
            dentro = [f[0] for f in entry["features"] if f[1] <= s["start"] <= f[2]]
            onde = f"em {dentro[0]}" if dentro else "espacador"
            cov = f"{s['cov']:.0f}" if s["cov"] is not None else "?"
            print(f"  {s['start']:>5}  {s['change']:<5} {s['kind']:<12} "
                  f"freq={s['freq']:.1f}%  cov={cov}  [{onde}]")
        entries.append({"unit": unit, "entry": entry, "snps": snps})

    title = None
    if len(species_found) == 1:
        title = next(iter(species_found)).replace("_", " ")

    print()
    common = a.xmax or max(e["entry"]["length"] for e in entries)
    # padrao: gera a figura junta E uma por unidade; --joint ou --separate limitam
    do_joint = a.both or a.joint or not a.separate
    do_sep = a.both or a.separate or not a.joint
    if do_joint:
        plot_figure(entries, a.out, a.name, a.free, title, a.labels, a.xmax)
    if do_sep:
        # separadas: mesma escala (pb) em todas, a nao ser com --free
        for e in entries:
            plot_figure([e], a.out, f"{e['unit']}_snps", a.free, title, a.labels, common)


if __name__ == "__main__":
    main()
