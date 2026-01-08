# Pheromone Phylogenetic Distance Analysis

## Scientific Background

Pheromones are chemical signals used by organisms for communication—attracting mates, signaling alarm, marking territory, and more. A fascinating observation is that **the same pheromone molecule can be used by multiple, sometimes distantly related species**.

This raises an evolutionary question:

> **How phylogenetically distant can two species be while still using the same pheromone molecule?**

This "phylogenetic reach" of chemical signals could reflect:
- **Conservation**: Ancestral pheromone systems retained across lineages
- **Convergent evolution**: Independent evolution of the same chemical signal
- **Biochemical constraints**: Limited chemical space for effective signaling molecules

## Research Question

We analyze the relationship between **pheromone sharing** and **phylogenetic distance** by:

1. Identifying pheromone compounds used by 2+ species
2. Calculating the evolutionary distance between all species pairs sharing each compound
3. Characterizing the distribution of phylogenetic "reach" across the pheromone chemical space

## Data Sources

| Source | Data | URL |
|--------|------|-----|
| **Pherobase** | Pheromone-species mappings | https://www.pherobase.com |
| **NCBI Taxonomy** | Taxonomic lineages & ranks | https://www.ncbi.nlm.nih.gov/taxonomy |
| **TimeTree** | Divergence times (millions of years) | http://timetree.org |

## Phylogenetic Distance Metrics

We calculate three complementary distance measures:

### 1. Taxonomic Path Length
Number of taxonomic ranks traversed from each species to their lowest common ancestor (LCA).

### 2. LCA Rank
The taxonomic level at which species share a common ancestor:
- **Genus**: Very close relatives (~2-15 Ma)
- **Family**: Same family, different genera (~15-60 Ma)
- **Order**: Same order, different families (~60-150 Ma)
- **Class**: Different orders (~150-300+ Ma)

### 3. Divergence Time
Estimated time since species diverged, in millions of years (Ma), from TimeTree or rank-based estimates.

## Installation

```bash
cd pheromone-phylo-distance
pip install -r requirements.txt
```

## Usage

```bash
# Run demo with sample data (no API access needed)
python main.py demo

# Generate sample visualizations
python generate_sample_data.py
python main.py visualize

# Full pipeline (requires internet access to APIs)
python main.py scrape    # Scrape Pherobase (several hours)
python main.py analyze   # Calculate phylogenetic distances
python main.py visualize # Generate figures

# Or run everything
python main.py all
```

## Output

### Data Files (`data/`)
- `pherobase_data.json` — Scraped pheromone-species mappings
- `analysis_results.json` — Phylogenetic distances for all shared compounds
- `analysis_summary.json` — Summary statistics and extreme cases

### Visualizations (`output/`)

| Figure | Description |
|--------|-------------|
| `divergence_time_distribution.png` | Histogram of maximum phylogenetic reach per compound |
| `lca_rank_distribution.png` | At what taxonomic level does pheromone sharing occur? |
| `species_vs_phylo_reach.png` | Does commonality correlate with phylogenetic reach? |
| `top_compounds_phylo_reach.png` | Compounds with greatest evolutionary span |
| `network_*.png` | Species relationship networks for specific compounds |

## Example Results (Sample Data)

| Metric | Value |
|--------|-------|
| Median phylogenetic reach | ~50 Ma |
| Maximum observed | ~145 Ma |
| Most common sharing level | Family |
| Cross-order sharing events | 22 pairs |

**Top pheromones by phylogenetic reach:**
1. (Z)-7-dodecenyl acetate — 145 Ma (spans Gelechiidae to Pyralidae)
2. Hexanal — 137 Ma (alarm pheromone across Hymenoptera)
3. 2-heptanone — 121 Ma (bee alarm pheromone)

## Project Structure

```
pheromone-phylo-distance/
├── main.py                 # Main entry point
├── requirements.txt        # Python dependencies
├── generate_sample_data.py # Demo data generator
├── scraper/
│   └── pherobase_scraper.py
├── phylo/
│   ├── ncbi_taxonomy.py    # NCBI Taxonomy API client
│   └── timetree.py         # TimeTree API client
├── analysis/
│   ├── shared_pheromone_analysis.py
│   └── visualize.py
├── data/                   # Scraped & analyzed data
└── output/                 # Generated figures
```

## Citation

If using Pherobase data, cite:
> El-Sayed AM (2025). The Pherobase: Database of Pheromones and Semiochemicals. http://www.pherobase.com

## License

Research use. Please respect Pherobase's terms of service when scraping.
