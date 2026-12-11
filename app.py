"""Streamlit interface for Project 15 (De Bruijn graph assembler).
Run:  streamlit run app.py
"""
import os
import streamlit as st
from debruijn import *
from debruijn.kmers import clean

st.set_page_config(page_title="De Bruijn Assembler", page_icon="🧬", layout="wide")
HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")

st.title("🧬 De Bruijn Graph Genome Assembler")
st.caption("Project 15 - k-mers as edges, Eulerian path check, Hierholzer traversal. Educational tool.")

# ---------------- sidebar: input ----------------
st.sidebar.header("Input")
mode = st.sidebar.radio("Source", ["Example dataset", "Reference sequence", "Upload FASTA reference",
                                   "K-mer list (multiset)", "Reads (FASTA upload)"])
k = st.sidebar.slider("k (k-mer length)", 2, 15, 4)
distinct = False
ref, kmers, error = None, None, None

try:
    if mode == "Example dataset":
        files = sorted(f for f in os.listdir(DATA) if f.endswith(".txt"))
        name = st.sidebar.selectbox("Dataset", files)
        kmers = read_kmer_file(os.path.join(DATA, name))
        st.sidebar.info(open(os.path.join(DATA, name)).readline().lstrip("# ").strip())
        k = len(kmers[0])
    elif mode == "Reference sequence":
        ref = clean(st.sidebar.text_input("Sequence (A/C/G/T)", "TAATGCCATGGGATGT"))
        kmers = generate_kmers(ref, k)
    elif mode == "Upload FASTA reference":
        up = st.sidebar.file_uploader("FASTA file", type=["fasta", "fa", "txt"])
        if up:
            tmp = os.path.join(HERE, "_upload.tmp"); open(tmp, "wb").write(up.getvalue())
            ref = read_fasta(tmp)[0][1]; os.remove(tmp)
            kmers = generate_kmers(ref, k)
    elif mode == "K-mer list (multiset)":
        txt = st.sidebar.text_area("One k-mer per line (repeat a line = repeated k-mer)", "ACGT\nCGTT\nGTTG\nTTGC\nTGCA", height=180)
        kmers = [clean(x) for x in txt.split() if x.strip()]
        if kmers: k = len(kmers[0])
    else:
        up = st.sidebar.file_uploader("Reads FASTA", type=["fasta", "fa", "txt"])
        distinct = st.sidebar.checkbox("Collapse duplicate k-mers (distinct)", False)
        if up:
            tmp = os.path.join(HERE, "_upload.tmp"); open(tmp, "wb").write(up.getvalue())
            reads = [s for _, s in read_fasta(tmp)]; os.remove(tmp)
            kmers = kmers_from_reads(reads, k, distinct)
except Exception as e:
    error = str(e)

if error:
    st.error(f"Input problem: {error}"); st.stop()
if not kmers:
    st.info("Choose or enter an input in the sidebar."); st.stop()

# ---------------- pipeline ----------------
try:
    g = DeBruijnGraph(kmers)
except ValueError as e:
    st.error(str(e)); st.stop()
chk = check_eulerian(g)

c1, c2, c3, c4 = st.columns(4)
s = g.summary()
c1.metric("k", g.k); c2.metric("Nodes", s["nodes"]); c3.metric("Edges (with duplicates)", s["edges"])
c4.metric("Parallel extra edges", s["parallel_edges_extra"])

if chk.kind == "invalid":
    st.error(f"❌ REJECTED - no single traversal uses every edge exactly once.  Reason: {chk.reason}")
elif chk.kind == "path":
    st.success(f"✅ Eulerian PATH exists. Start = {chk.start}, End = {chk.end}")
else:
    st.success("✅ Eulerian CIRCUIT exists (all nodes balanced and connected).")

tab1, tab2, tab3, tab4, tab5 = st.tabs(["1. K-mers", "2. Graph & degrees", "3. Traversal (Hierholzer)",
                                         "4. Assembly & evaluation", "5. Ambiguity"])

with tab1:
    cnt = kmer_counts(kmers)
    st.write(f"Total k-mers: **{len(kmers)}**, distinct: **{len(cnt)}**, repeated: **{sum(1 for v in cnt.values() if v > 1)}**")
    st.dataframe([{"k-mer": a, "prefix node": a[:-1], "suffix node": a[1:], "multiplicity": b}
                  for a, b in sorted(cnt.items())], width="stretch")

with tab2:
    left, right = st.columns([1, 1])
    with left:
        st.subheader("Degree table")
        st.dataframe([{"node": n, "in": g.indeg[n], "out": g.outdeg[n], "out-in": g.balance(n),
                       "role": "START (+1)" if g.balance(n) == 1 else "END (-1)" if g.balance(n) == -1
                       else "balanced" if g.balance(n) == 0 else "UNBALANCED"} for n in g.nodes],
                     width="stretch")
        st.subheader("Adjacency")
        st.code(g.adjacency_report())
    with right:
        st.subheader("Graph")
        if len(g.nodes) <= 60:
            st.graphviz_chart(g.to_dot())
        else:
            st.warning("Graph too large to draw (more than 60 nodes).")

with tab3:
    if not chk.ok:
        st.warning("No traversal: the graph was rejected by the Eulerian check.")
    else:
        trace = []
        _, _, path, seq = assemble(kmers, trace=trace)
        st.code(" -> ".join(path))
        okay = verify_all_edges_used(g, path)
        (st.success if okay else st.error)(f"All {len(g.edges)} edges used exactly once: {okay}")
        with st.expander("Hierholzer step-by-step trace"):
            st.code("\n".join(trace))

with tab4:
    if not chk.ok:
        st.warning("Nothing to assemble.")
    else:
        st.subheader("Assembled sequence")
        st.code(seq)
        if ref:
            ev = evaluate(seq, ref)
            a, b, c = st.columns(3)
            a.metric("Exact match", "Yes" if ev["exact"] else "No")
            b.metric("Edit distance", ev["edit_distance"])
            c.metric("Length (asm / ref)", f"{ev['len_assembled']} / {ev['len_reference']}")
        else:
            st.caption("No reference given (k-mer / reads input), so no exact-match or edit-distance evaluation.")

with tab5:
    if not chk.ok:
        st.warning("Nothing to analyse.")
    else:
        alts, complete = enumerate_assemblies(g, chk.start)
        st.write(f"Distinct valid assemblies: **{len(alts)}**" + ("" if complete else " (enumeration capped, more exist)"))
        if len(alts) == 1:
            st.success("Unique reconstruction: no ambiguity at this k.")
        else:
            st.warning("Ambiguous: several different sequences contain exactly the same k-mers.")
            rows = [{"assembly": a, **({"is reference": a == ref, "edit distance": edit_distance(a, ref)} if ref else {})}
                    for a in sorted(alts)[:50]]
            st.dataframe(rows, width="stretch")
            st.caption("Ambiguity comes from repeated (k-1)-mer nodes. A larger k usually removes it.")
