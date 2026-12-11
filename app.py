"""Streamlit explorer for Kauffman's NK fitness landscape."""

import streamlit as st

from nk_landscape import NKLandscape, analyse_exhaustive
from nk_landscape.visualisation import (
    fitness_distribution,
    fitness_landscape_map,
    fitness_landscape_surface,
    fitness_rank_plot,
)

st.set_page_config(page_title="NK Landscape Explorer", layout="wide")
st.title("NK Fitness Landscape Explorer")
st.write(
    "Explore Kauffman's binary NK model. N controls the number of loci; "
    "K controls how many other loci affect each locus's contribution."
)

with st.sidebar:
    st.header("Landscape settings")
    n = st.slider("N — number of loci", min_value=2, max_value=20, value=10)
    k = st.slider("K — interacting loci", min_value=0, max_value=n - 1, value=min(2, n - 1))
    structure = st.selectbox("Interaction structure", ["random", "adjacent"])
    seed = st.number_input("Random seed", min_value=0, max_value=2**31 - 1, value=42)
    st.caption("Changing any setting generates a new, reproducible landscape.")

landscape = NKLandscape(n=n, k=k, seed=int(seed), interactions=structure)
genotype_input = st.text_input("Evaluate a genotype (0/1 string)", value="0" * n)
if len(genotype_input) == n and set(genotype_input) <= {"0", "1"}:
    col1, col2 = st.columns(2)
    with col1:
        st.metric("Genotype fitness", f"{landscape.fitness(genotype_input):.5f}")
    with col2:
        st.write("Locus contributions")
        st.write([round(float(x), 4) for x in landscape.contributions(genotype_input)])
else:
    st.info(f"Enter exactly {n} binary digits.")

st.divider()
st.subheader("Fitness landscape visualisation")
if n <= 16:
    genotypes, fitnesses = landscape.enumerate_fitness(max_n=16)
    result = analyse_exhaustive(landscape, max_n=16)
    a, b, c, d = st.columns(4)
    a.metric("Genotypes", f"{result.genotype_count:,}")
    b.metric("Local optima", result.local_optima_count)
    c.metric("Global optimum", result.global_optimum)
    d.metric("Maximum fitness", f"{result.global_optimum_fitness:.5f}")

    map_tab, surface_tab, distribution_tab, rank_tab = st.tabs(
        ["2D landscape map", "3D surface", "Fitness distribution", "Ranked fitness"]
    )
    with map_tab:
        st.caption(
            "Every cell is one genotype. Gray-code ordering makes horizontal "
            "and vertical neighbours differ by one locus. White circles mark "
            "strict local optima; the red star marks the global optimum."
        )
        st.pyplot(
            fitness_landscape_map(landscape, fitnesses, result, max_n=16),
            clear_figure=True,
            use_container_width=True,
        )
    with surface_tab:
        if n <= 12:
            st.pyplot(
                fitness_landscape_surface(landscape, fitnesses, max_n=12),
                clear_figure=True,
                use_container_width=True,
            )
        else:
            st.info("The 3D surface is limited to N <= 12 to keep rendering responsive. The 2D map supports N <= 16.")
    with distribution_tab:
        st.pyplot(fitness_distribution(fitnesses), clear_figure=True, use_container_width=True)
    with rank_tab:
        st.pyplot(fitness_rank_plot(fitnesses), clear_figure=True, use_container_width=True)

    st.write(
        f"Mean fitness: **{result.mean_fitness:.5f}**  |  "
        f"Standard deviation: **{result.fitness_std:.5f}**  |  "
        f"Local-optimum fraction: **{result.ruggedness:.4f}**"
    )
    with st.expander("List local optima"):
        st.write(", ".join(result.local_optima) if result.local_optima else "None")
else:
    st.warning(
        "Exhaustive visualisation is disabled above N=16 because the number "
        "of genotypes grows exponentially (2^N). Reduce N to view the full landscape."
    )
