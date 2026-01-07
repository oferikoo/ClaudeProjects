"""
Visualization Module
Creates plots and figures for pheromone phylogenetic distance analysis.
"""

import json
import numpy as np
from pathlib import Path
from typing import Dict, List, Optional
from collections import defaultdict
import logging

logging.basicConfig(level=logging.INFO, format='%(asctime)s - %(levelname)s - %(message)s')
logger = logging.getLogger(__name__)

# Try importing visualization libraries
try:
    import matplotlib.pyplot as plt
    import matplotlib.patches as mpatches
    HAS_MATPLOTLIB = True
except ImportError:
    HAS_MATPLOTLIB = False
    logger.warning("matplotlib not installed. Install with: pip install matplotlib")

try:
    import seaborn as sns
    HAS_SEABORN = True
except ImportError:
    HAS_SEABORN = False

try:
    import networkx as nx
    HAS_NETWORKX = True
except ImportError:
    HAS_NETWORKX = False


class PheromoneVisualizer:
    """Creates visualizations for pheromone phylogenetic analysis."""

    # Taxonomic rank order for consistent plotting
    RANK_ORDER = [
        'species', 'subgenus', 'genus', 'subtribe', 'tribe', 'subfamily',
        'family', 'superfamily', 'infraorder', 'suborder', 'order',
        'superorder', 'class', 'phylum'
    ]

    def __init__(self, data_dir: str = "data", output_dir: str = "output"):
        self.data_dir = Path(data_dir)
        self.output_dir = Path(output_dir)
        self.output_dir.mkdir(exist_ok=True)

        self.results = None
        self.summary = None

        if HAS_SEABORN:
            sns.set_style("whitegrid")
            sns.set_palette("husl")

    def load_results(self, results_file: str = None):
        """Load analysis results."""
        if results_file is None:
            results_file = self.data_dir / 'analysis_results.json'

        with open(results_file) as f:
            self.results = json.load(f)

        # Load summary if available
        summary_file = self.data_dir / 'analysis_summary.json'
        if summary_file.exists():
            with open(summary_file) as f:
                data = json.load(f)
                self.summary = data.get('summary', {})

        logger.info(f"Loaded {len(self.results)} compound results")

    def plot_divergence_time_distribution(self, save: bool = True) -> Optional[plt.Figure]:
        """
        Plot distribution of maximum divergence times across compounds.
        Shows how far phylogenetically pheromones can "reach".
        """
        if not HAS_MATPLOTLIB:
            logger.error("matplotlib required for this visualization")
            return None

        # Extract max divergence times
        max_times = []
        for r in self.results:
            if r['max_divergence_time_mya'] is not None:
                max_times.append(r['max_divergence_time_mya'])

        if not max_times:
            logger.warning("No divergence time data available")
            return None

        fig, axes = plt.subplots(1, 2, figsize=(14, 5))

        # Histogram
        ax1 = axes[0]
        ax1.hist(max_times, bins=30, edgecolor='black', alpha=0.7, color='steelblue')
        ax1.set_xlabel('Maximum Divergence Time (Ma)', fontsize=12)
        ax1.set_ylabel('Number of Compounds', fontsize=12)
        ax1.set_title('Distribution of Phylogenetic Reach\n(Max divergence time for each shared pheromone)', fontsize=12)
        ax1.axvline(np.median(max_times), color='red', linestyle='--', label=f'Median: {np.median(max_times):.1f} Ma')
        ax1.axvline(np.mean(max_times), color='orange', linestyle='--', label=f'Mean: {np.mean(max_times):.1f} Ma')
        ax1.legend()

        # Cumulative distribution
        ax2 = axes[1]
        sorted_times = np.sort(max_times)
        cumulative = np.arange(1, len(sorted_times) + 1) / len(sorted_times)
        ax2.plot(sorted_times, cumulative, linewidth=2, color='steelblue')
        ax2.fill_between(sorted_times, cumulative, alpha=0.3)
        ax2.set_xlabel('Divergence Time (Ma)', fontsize=12)
        ax2.set_ylabel('Cumulative Proportion of Compounds', fontsize=12)
        ax2.set_title('Cumulative Distribution of Phylogenetic Reach', fontsize=12)

        # Add reference lines for geological periods
        periods = [(66, 'K-Pg'), (252, 'P-T'), (541, 'Cambrian')]
        for time, name in periods:
            if time <= max(max_times):
                ax2.axvline(time, color='gray', linestyle=':', alpha=0.5)
                ax2.text(time + 5, 0.1, name, rotation=90, fontsize=8, alpha=0.7)

        plt.tight_layout()

        if save:
            filepath = self.output_dir / 'divergence_time_distribution.png'
            plt.savefig(filepath, dpi=150, bbox_inches='tight')
            logger.info(f"Saved: {filepath}")

        return fig

    def plot_lca_rank_distribution(self, save: bool = True) -> Optional[plt.Figure]:
        """
        Plot distribution of lowest common ancestor ranks.
        Shows at what taxonomic level pheromones are typically shared.
        """
        if not HAS_MATPLOTLIB:
            return None

        # Aggregate LCA ranks across all pair comparisons
        rank_counts = defaultdict(int)
        for r in self.results:
            for rank, count in r.get('lca_distribution', {}).items():
                rank_counts[rank] += count

        if not rank_counts:
            logger.warning("No LCA rank data available")
            return None

        # Order ranks by taxonomic hierarchy
        ordered_ranks = [r for r in self.RANK_ORDER if r in rank_counts]
        ordered_ranks += [r for r in rank_counts if r not in ordered_ranks]  # Add any unknown ranks

        counts = [rank_counts[r] for r in ordered_ranks]

        fig, ax = plt.subplots(figsize=(12, 6))

        colors = plt.cm.RdYlGn(np.linspace(0.2, 0.8, len(ordered_ranks)))[::-1]

        bars = ax.bar(range(len(ordered_ranks)), counts, color=colors, edgecolor='black')
        ax.set_xticks(range(len(ordered_ranks)))
        ax.set_xticklabels(ordered_ranks, rotation=45, ha='right', fontsize=10)
        ax.set_xlabel('Lowest Common Ancestor Rank', fontsize=12)
        ax.set_ylabel('Number of Species Pairs', fontsize=12)
        ax.set_title('Taxonomic Level of Pheromone Sharing\n(At what rank do species pairs share a common ancestor?)', fontsize=12)

        # Add count labels on bars
        for bar, count in zip(bars, counts):
            height = bar.get_height()
            ax.annotate(f'{count:,}',
                       xy=(bar.get_x() + bar.get_width() / 2, height),
                       xytext=(0, 3),
                       textcoords="offset points",
                       ha='center', va='bottom', fontsize=8)

        plt.tight_layout()

        if save:
            filepath = self.output_dir / 'lca_rank_distribution.png'
            plt.savefig(filepath, dpi=150, bbox_inches='tight')
            logger.info(f"Saved: {filepath}")

        return fig

    def plot_species_vs_phylo_reach(self, save: bool = True) -> Optional[plt.Figure]:
        """
        Scatter plot: number of species sharing a pheromone vs max phylogenetic distance.
        Tests whether more commonly-used pheromones span greater evolutionary distances.
        """
        if not HAS_MATPLOTLIB:
            return None

        species_counts = []
        max_div_times = []
        compound_names = []

        for r in self.results:
            if r['max_divergence_time_mya'] is not None:
                species_counts.append(r['species_count'])
                max_div_times.append(r['max_divergence_time_mya'])
                compound_names.append(r['compound'])

        if not species_counts:
            return None

        fig, ax = plt.subplots(figsize=(10, 8))

        scatter = ax.scatter(species_counts, max_div_times, alpha=0.6, s=50, c='steelblue', edgecolors='white')

        ax.set_xlabel('Number of Species Using Pheromone', fontsize=12)
        ax.set_ylabel('Maximum Divergence Time (Ma)', fontsize=12)
        ax.set_title('Pheromone Commonality vs Phylogenetic Reach', fontsize=12)

        # Add trend line
        if len(species_counts) > 2:
            z = np.polyfit(species_counts, max_div_times, 1)
            p = np.poly1d(z)
            x_line = np.linspace(min(species_counts), max(species_counts), 100)
            ax.plot(x_line, p(x_line), "r--", alpha=0.8, label=f'Trend line')

            # Calculate correlation
            corr = np.corrcoef(species_counts, max_div_times)[0, 1]
            ax.text(0.05, 0.95, f'r = {corr:.3f}', transform=ax.transAxes,
                   fontsize=10, verticalalignment='top')

        # Label outliers (top 5 by divergence time)
        top_indices = np.argsort(max_div_times)[-5:]
        for i in top_indices:
            ax.annotate(compound_names[i][:20], (species_counts[i], max_div_times[i]),
                       xytext=(5, 5), textcoords='offset points', fontsize=8, alpha=0.7)

        plt.tight_layout()

        if save:
            filepath = self.output_dir / 'species_vs_phylo_reach.png'
            plt.savefig(filepath, dpi=150, bbox_inches='tight')
            logger.info(f"Saved: {filepath}")

        return fig

    def plot_top_compounds_phylo_reach(self, top_n: int = 20, save: bool = True) -> Optional[plt.Figure]:
        """
        Bar chart of top compounds by phylogenetic reach.
        """
        if not HAS_MATPLOTLIB:
            return None

        # Sort by max divergence time
        sorted_results = sorted(
            [r for r in self.results if r['max_divergence_time_mya'] is not None],
            key=lambda x: x['max_divergence_time_mya'],
            reverse=True
        )[:top_n]

        if not sorted_results:
            return None

        compounds = [r['compound'][:30] for r in sorted_results]  # Truncate long names
        times = [r['max_divergence_time_mya'] for r in sorted_results]
        species_counts = [r['species_count'] for r in sorted_results]

        fig, ax = plt.subplots(figsize=(12, 8))

        # Color by species count
        colors = plt.cm.viridis(np.array(species_counts) / max(species_counts))

        bars = ax.barh(range(len(compounds)), times, color=colors, edgecolor='black')
        ax.set_yticks(range(len(compounds)))
        ax.set_yticklabels(compounds, fontsize=9)
        ax.set_xlabel('Maximum Divergence Time (Ma)', fontsize=12)
        ax.set_title(f'Top {top_n} Pheromones by Phylogenetic Reach', fontsize=12)
        ax.invert_yaxis()

        # Add species count as text
        for i, (bar, sc) in enumerate(zip(bars, species_counts)):
            width = bar.get_width()
            ax.text(width + 2, bar.get_y() + bar.get_height()/2,
                   f'n={sc}', va='center', fontsize=8, alpha=0.7)

        # Colorbar for species count
        sm = plt.cm.ScalarMappable(cmap='viridis', norm=plt.Normalize(min(species_counts), max(species_counts)))
        sm.set_array([])
        cbar = plt.colorbar(sm, ax=ax, shrink=0.5)
        cbar.set_label('Number of Species', fontsize=10)

        plt.tight_layout()

        if save:
            filepath = self.output_dir / 'top_compounds_phylo_reach.png'
            plt.savefig(filepath, dpi=150, bbox_inches='tight')
            logger.info(f"Saved: {filepath}")

        return fig

    def plot_pheromone_network(self, compound_name: str, save: bool = True) -> Optional[plt.Figure]:
        """
        Create a network visualization for a specific pheromone showing
        the species that share it and their phylogenetic relationships.
        """
        if not HAS_MATPLOTLIB or not HAS_NETWORKX:
            logger.warning("Requires matplotlib and networkx")
            return None

        # Find the compound data
        compound_data = None
        for r in self.results:
            if r['compound'] == compound_name:
                compound_data = r
                break

        if compound_data is None:
            logger.error(f"Compound not found: {compound_name}")
            return None

        # Build network
        G = nx.Graph()

        # Add species nodes
        for species in compound_data['species_list']:
            G.add_node(species, node_type='species')

        # Add edges based on LCA rank (closer species = thicker edge)
        rank_weights = {rank: i+1 for i, rank in enumerate(self.RANK_ORDER)}

        for pair in compound_data['pairs']:
            sp1, sp2 = pair['species1'], pair['species2']
            rank = pair.get('lca_rank', 'unknown')
            weight = rank_weights.get(rank, 10)
            G.add_edge(sp1, sp2, weight=1/weight, lca_rank=rank)

        fig, ax = plt.subplots(figsize=(14, 10))

        # Layout
        pos = nx.spring_layout(G, k=2, iterations=50)

        # Draw edges colored by LCA rank
        edge_colors = []
        for (u, v, d) in G.edges(data=True):
            rank = d.get('lca_rank', 'unknown')
            idx = self.RANK_ORDER.index(rank) if rank in self.RANK_ORDER else len(self.RANK_ORDER)
            edge_colors.append(idx)

        edges = nx.draw_networkx_edges(
            G, pos, ax=ax,
            edge_color=edge_colors,
            edge_cmap=plt.cm.RdYlGn_r,
            edge_vmin=0, edge_vmax=len(self.RANK_ORDER),
            width=1.5, alpha=0.6
        )

        # Draw nodes
        nx.draw_networkx_nodes(G, pos, ax=ax, node_size=300, node_color='lightblue', edgecolors='black')

        # Draw labels (abbreviated species names)
        labels = {n: n.split()[0][0] + '. ' + ' '.join(n.split()[1:])[:8] for n in G.nodes()}
        nx.draw_networkx_labels(G, pos, labels, ax=ax, font_size=8)

        ax.set_title(f'Species Network for: {compound_name}\n({len(compound_data["species_list"])} species)', fontsize=12)
        ax.axis('off')

        # Colorbar for edge colors (LCA rank)
        sm = plt.cm.ScalarMappable(cmap=plt.cm.RdYlGn_r, norm=plt.Normalize(0, len(self.RANK_ORDER)))
        sm.set_array([])
        cbar = plt.colorbar(sm, ax=ax, shrink=0.5, ticks=range(0, len(self.RANK_ORDER), 2))
        cbar.set_ticklabels([self.RANK_ORDER[i] for i in range(0, len(self.RANK_ORDER), 2)])
        cbar.set_label('LCA Rank (phylogenetic distance)', fontsize=10)

        plt.tight_layout()

        if save:
            safe_name = compound_name.replace('/', '_').replace(' ', '_')[:30]
            filepath = self.output_dir / f'network_{safe_name}.png'
            plt.savefig(filepath, dpi=150, bbox_inches='tight')
            logger.info(f"Saved: {filepath}")

        return fig

    def create_all_visualizations(self):
        """Generate all available visualizations."""
        if self.results is None:
            self.load_results()

        logger.info("Generating all visualizations...")

        self.plot_divergence_time_distribution()
        self.plot_lca_rank_distribution()
        self.plot_species_vs_phylo_reach()
        self.plot_top_compounds_phylo_reach()

        # Create network for top compound
        if self.results:
            top_compound = max(
                [r for r in self.results if r['max_divergence_time_mya'] is not None],
                key=lambda x: x['max_divergence_time_mya'],
                default=None
            )
            if top_compound:
                self.plot_pheromone_network(top_compound['compound'])

        logger.info(f"All visualizations saved to {self.output_dir}")


def main():
    """Generate visualizations from analysis results."""
    import argparse

    parser = argparse.ArgumentParser(description='Visualize pheromone phylogenetic analysis')
    parser.add_argument('--data-dir', default='data', help='Directory with analysis results')
    parser.add_argument('--output-dir', default='output', help='Directory for output images')

    args = parser.parse_args()

    visualizer = PheromoneVisualizer(data_dir=args.data_dir, output_dir=args.output_dir)
    visualizer.create_all_visualizations()


if __name__ == '__main__':
    main()
