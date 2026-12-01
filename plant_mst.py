"""Plant similarity network from rbcL sequences."""
import heapq

import matplotlib.pyplot as plt
import networkx as nx
import numpy as np
import pandas as pd
from Bio.SeqIO.FastaIO import SimpleFastaParser


def read_fasta(filename):
    """Read a FASTA file and returns a list."""
    sequences = []
    with open(filename, "r") as f:
        for header, sequence in SimpleFastaParser(f):
            parts = header.split()
            entry = {
                "id": parts[0],
                "species": " ".join(parts[1:3]),
                "sequence": sequence,
                "length": len(sequence)
            }
            sequences.append(entry)
    if not sequences:
        raise ValueError("FASTA file is empty or has no records.")
    return sequences


def calc_percent_identity(seq1, seq2):
    if len(seq1) != len(seq2):
        raise ValueError("Sequences must be the same length.")

    matches = 0
    compared = 0

    for a, b in zip(seq1, seq2):
        if a == "-" or b == "-":
            continue
        compared += 1
        if a == b:
            matches += 1

    print(matches/compared * 100)
    if compared == 0:
        return 0.0
    else:
        return (matches/compared) * 100


def create_matrix(sequences):
    # Initialize an empty V x V matrix with all 0s
    names = [s["species"] for s in sequences]
    n = len(sequences)

    matrix = np.zeros((n, n))
    for i in range(n):
        for j in range(n):
            matrix[i, j] = calc_percent_identity(sequences[i]["sequence"],
                                              sequences[j]["sequence"])
            
    np.fill_diagonal(matrix, 0)
    return pd.DataFrame(matrix, index=names, columns=names)


def prims_maxST(graph, start):
    """Apply a modified version of Prim's algorithm to identify the strongest evolutionary relationships between the species."""
    priority_queue = []
    visited = set()
    mst_edges = []
    total_cost = 0

    visited.add(start)
    for neighbor, weight in graph[start].items():
        # Push -weight so the largest positive weight is popped first
        heapq.heappush(priority_queue, (-weight, start, neighbor))

    while priority_queue:
        neg_weight, u, v = heapq.heappop(priority_queue)
        if v not in visited:
            visited.add(v)
            weight = -neg_weight
            mst_edges.append((u, v))
            total_cost += weight

            for neighbor, next_weight in graph[v].items():
                if neighbor not in visited:
                    heapq.heappush(priority_queue, (-next_weight, v, neighbor))

    return mst_edges, total_cost



def visualize_similarity_network(matrix, mst_edges):
    """Visualize weighted plant similarity network and maximum spanning tree."""

    graph = nx.Graph()
    species = matrix.index.tolist()
    graph.add_nodes_from(species)

    # Add all pairwise connections and their percent identity weights
    for i in range(len(species)):
        for j in range(i + 1, len(species)):
            weight = matrix.iloc[i, j]
            graph.add_edge(
                species[i],
                species[j],
                weight=weight
            )

    # Construct maximum spanning tree graph
    mst = nx.Graph()
    mst.add_nodes_from(species)

    for u, v in mst_edges:
        mst.add_edge(u, v, weight=matrix.loc[u, v])

    # Use identical node positions for both graphs
    positions = nx.spring_layout(
        graph, seed=42, k=1.2, iterations=200
    )

    labels = {
        name: name.replace(" ", "\n")
        for name in species
    }

    # Extract original network edge weights
    edge_weights = [
        data["weight"]
        for u, v, data in graph.edges(data=True)
    ]

    min_weight = min(edge_weights)
    max_weight = max(edge_weights)

    # Scale edge thickness according to percent identity
    edge_widths = [
        1 + 3 * (w - min_weight) / (max_weight - min_weight)
        for w in edge_weights
    ]

    fig, axes = plt.subplots(1, 2, figsize=(20, 8))

    # ---------------------------------
    # Original Weighted Similarity Network
    # ---------------------------------

    nx.draw_networkx_nodes(
        graph, positions,
        node_size=1800,
        node_color="lightblue",
        ax=axes[0]
    )

    nx.draw_networkx_edges(
        graph, positions,
        edge_color=edge_weights,
        edge_cmap=plt.cm.viridis,
        edge_vmin=min_weight,
        edge_vmax=max_weight,
        width=edge_widths,
        alpha=0.85,
        ax=axes[0]
    )

    nx.draw_networkx_labels(
        graph, positions,
        labels=labels,
        font_size=8,
        ax=axes[0]
    )

    # Add color bar explaining edge weights
    norm = plt.Normalize(min_weight, max_weight)
    sm = plt.cm.ScalarMappable(
        cmap=plt.cm.viridis,
        norm=norm
    )
    sm.set_array([])

    fig.colorbar(
        sm,
        ax=axes[0],
        label="Percent Identity (%)",
        shrink=0.7
    )

    axes[0].set_title(
        "Original Weighted Plant Similarity Network",
        fontsize=13
    )

    # ---------------------------------
    # Maximum Spanning Tree
    # ---------------------------------

    nx.draw_networkx_nodes(
        mst, positions,
        node_size=1800,
        node_color="lightgreen",
        ax=axes[1]
    )

    nx.draw_networkx_edges(
        mst, positions,
        edge_color="darkgreen",
        width=2.5,
        ax=axes[1]
    )

    nx.draw_networkx_labels(
        mst, positions,
        labels=labels,
        font_size=8,
        ax=axes[1]
    )

    # Display exact percent identity values
    edge_labels = {
        (u, v): f"{data['weight']:.2f}%"
        for u, v, data in mst.edges(data=True)
    }

    nx.draw_networkx_edge_labels(
        mst, positions,
        edge_labels=edge_labels,
        font_size=9,
        ax=axes[1]
    )

    axes[1].set_title(
        "Maximum Spanning Tree (Prim's Algorithm)",
        fontsize=13
    )

    for ax in axes:
        ax.axis("off")

    plt.tight_layout()

    plt.savefig(
        "plant_similarity_network.png",
        dpi=300,
        bbox_inches="tight"
    )

    plt.show()


def main():
    """Read the sequences and show the pairwise distances."""
    sequences = read_fasta("rbcL.fasta")
    print(f"Loaded {len(sequences)} species")

    pi_matrix = create_matrix(sequences)
    print("Matrix representation of our graph:")
    print(pi_matrix.round(2))

    mst_edges, total_weight = prims_maxST(pi_matrix, "Pinus strobus")

    print("Maximum Spanning Tree Edges:")
    print(mst_edges)

    print(f"Total MST Weight: {total_weight:.4f}")

    visualize_similarity_network(pi_matrix, mst_edges)


if __name__ == "__main__":
    main() 
