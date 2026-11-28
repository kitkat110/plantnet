# PlantNet 🌱
### A Bioinformatics and Graph Theory Approach to Plant Genetic Similarity Networks

---

## Overview

Understanding genetic similarities across plant species provides insight into shared molecular characteristics and evolutionary relationships. The chloroplast *rbcL* gene, which encodes the large subunit of RuBisCO, is widely used in plant DNA barcoding and molecular studies due to its utility in comparing plant sequences.

PlantNet uses *rbcL* nucleotide sequences from eight plant species to construct a weighted genetic similarity network. Pairwise sequence comparisons are used to calculate percent identity, which serves as the edge weight between species in an undirected graph.

Using a modified implementation of **Prim's algorithm**, PlantNet identifies a Maximum Spanning Tree (MaxST) that preserves connectivity while maximizing the total sequence similarity across selected edges. The resulting network provides a simplified representation of the strongest overall genetic similarity connections among the sampled species.

![Plant Similarity Network](plant_similarity_network.png)

## Features

- **FASTA sequence parser** — extract species identifiers, nucleotide sequences, and sequence lengths using Biopython
- **Pairwise sequence comparison** — calculate nucleotide percent identity between all species while excluding alignment gaps
- **Weighted adjacency matrix** — represent pairwise genetic similarities as a matrix using NumPy and Pandas
- **Maximum spanning tree** — implement Prim's algorithm with a priority queue to identify the strongest overall connections between species
- **Weighted network visualization** — visualize all pairwise similarities using edge color gradients and thickness proportional to percent identity
- **MST visualization** — display the seven selected connections with labeled percent identity values

## Data

The dataset contains eight aligned chloroplast *rbcL* nucleotide sequences in FASTA format.

| Species | Common Name |
|---------|-------------|
| *Oryza sativa* | Rice |
| *Zea mays* | Corn |
| *Triticum aestivum* | Wheat |
| *Arabidopsis thaliana* | Thale cress |
| *Solanum lycopersicum* | Tomato |
| *Glycine max* | Soybean |
| *Helianthus annuus* | Sunflower |
| *Pinus strobus* | Eastern white pine |

| Source | Description |
|--------|-------------|
| `rbcL.fasta` | Eight aligned plant chloroplast *rbcL* nucleotide sequences |

## Methods

### Pipeline (`main.py`)

```text
read_fasta()                    →  Parse nucleotide sequences from FASTA
calc_percent_identity()         →  Calculate pairwise sequence identity
create_matrix()                 →  Generate weighted adjacency matrix
prims_max_spanning_tree()       →  Construct maximum spanning tree
visualize_similarity_network()  →  Generate weighted graph visualizations
```

### Pairwise Sequence Identity

Percent identity is calculated between every pair of aligned nucleotide sequences:

\[
\text{Percent Identity} =
\frac{\text{Matching Positions}}
{\text{Compared Positions}} \times 100
\]

Positions containing gaps (`-`) in either sequence are excluded from the comparison.

The resulting percent identity values are used as edge weights in an undirected, fully connected graph.

### Maximum Spanning Tree

A **Maximum Spanning Tree (MaxST)** is constructed using a modified implementation of Prim's algorithm.

Unlike a minimum spanning tree, which minimizes total edge weight, a maximum spanning tree maximizes the total weight of the selected edges. Since edge weights represent sequence similarity, the algorithm prioritizes the most similar connections.

The algorithm uses a priority queue implemented with Python's `heapq` module. Because Python's heap is a min-heap, edge weights are negated so that the highest original similarity value is selected first.

Starting from *Pinus strobus*, the algorithm:

1. Initializes the starting species as visited.
2. Adds its neighboring edges to the priority queue.
3. Selects the highest-weight edge connecting a visited species to an unvisited species.
4. Adds the selected edge and marks the new species as visited.
5. Repeats until all eight species are connected.

The resulting spanning tree contains seven edges and maximizes the total sequence similarity while avoiding cycles.

### Graph Visualization

NetworkX and Matplotlib are used to visualize the original weighted network and the resulting maximum spanning tree.

| Visualization | Representation |
|---------------|----------------|
| Original Similarity Network | All 28 pairwise connections, with edge color and thickness representing percent identity |
| Maximum Spanning Tree | Seven selected edges with labeled percent identity values |

Both visualizations use the same node positions to facilitate comparison between the fully connected network and its maximum spanning tree.

## Results

The pairwise sequence comparisons revealed several patterns:

- *Oryza sativa*, *Zea mays*, and *Triticum aestivum* exhibited high sequence similarity, consistent with their shared classification within Poaceae.
- *Glycine max* and *Helianthus annuus* exhibited the highest pairwise identity among the sampled eudicots (91.37%).
- *Pinus strobus* exhibited relatively lower sequence identity compared to the other sampled species.

### Maximum Spanning Tree Results

Starting from *Pinus strobus*, Prim's algorithm produced seven connections across the eight species.

| Connection | Percent Identity |
|------------|-----------------:|
| *Pinus strobus* – *Glycine max* | 86.53% |
| *Glycine max* – *Helianthus annuus* | 91.37% |
| *Helianthus annuus* – *Solanum lycopersicum* | 90.74% |
| *Glycine max* – *Arabidopsis thaliana* | 90.60% |
| *Glycine max* – *Triticum aestivum* | 87.23% |
| *Triticum aestivum* – *Oryza sativa* | 95.72% |
| *Oryza sativa* – *Zea mays* | 95.37% |

**Total Maximum Spanning Tree Weight: 637.5439**

The algorithm reduces the original network from 28 pairwise connections to seven selected edges while maintaining connectivity across all eight species.

## Tech Stack

| Tool | Purpose |
|------|---------|
| [Python](https://www.python.org/) | Core implementation |
| [Biopython](https://biopython.org/) | FASTA parsing and sequence processing |
| [NumPy](https://numpy.org/) | Numerical operations and similarity matrix construction |
| [Pandas](https://pandas.pydata.org/) | Adjacency matrix representation |
| [NetworkX](https://networkx.org/) | Weighted graph construction and visualization |
| [Matplotlib](https://matplotlib.org/) | Graph visualization and plotting |
| [heapq](https://docs.python.org/3/library/heapq.html) | Priority queue implementation for Prim's algorithm |

## Installation

### 1. Clone the repository

```bash
git clone https://github.com/YOUR_USERNAME/plantnet.git
cd plantnet
```

### 2. Install dependencies

```bash
pip install -r requirements.txt
```

Alternatively:

```bash
pip install biopython numpy pandas networkx matplotlib
```

## Usage

### Run the program

Ensure the aligned FASTA file `rbcL.fasta` is in the project directory.

```bash
python main.py
```

### Output

The program will:

1. Parse the eight nucleotide sequences.
2. Calculate pairwise percent identity.
3. Generate and display the weighted adjacency matrix.
4. Construct the maximum spanning tree using Prim's algorithm.
5. Print the selected edges and total spanning tree weight.
6. Generate and save the graph visualization as `plant_similarity_network.png`.

## Directory Structure

```text
plantnet/
├── rbcL.fasta                      # Aligned nucleotide sequences
├── main.py                         # Sequence analysis and graph algorithms
├── plant_similarity_network.png    # Weighted network visualization
├── requirements.txt                # Python dependencies
└── README.md
```

## Limitations

- **Single-gene analysis:** The network is based exclusively on *rbcL* sequences and may not represent genome-wide genetic relationships.
- **Sequence alignment:** The program assumes input sequences are already aligned and have equal lengths.
- **Percent identity:** Raw nucleotide identity does not account for evolutionary substitution models or multiple substitutions.
- **Phylogenetic interpretation:** The maximum spanning tree represents optimized sequence similarity connections, not evolutionary ancestry or a phylogenetic reconstruction.

## Potential Improvements

- Incorporate additional chloroplast and nuclear genes for multilocus comparisons.
- Implement evolutionary distance calculations using nucleotide substitution models.
- Compare maximum spanning tree results with phylogenetic reconstruction methods.
- Develop interactive network visualizations for exploring individual species connections.

## References

- [NCBI Nucleotide Database](https://www.ncbi.nlm.nih.gov/nuccore/) — Nucleotide sequence records.