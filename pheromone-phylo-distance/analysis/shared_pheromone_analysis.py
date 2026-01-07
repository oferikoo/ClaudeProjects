"""
Shared Pheromone Analysis
Analyzes phylogenetic distances between species that share pheromone compounds.
"""

import json
import sys
from pathlib import Path
from typing import Dict, List, Tuple, Optional
from itertools import combinations
from collections import defaultdict
import logging

# Add parent directory to path for imports
sys.path.insert(0, str(Path(__file__).parent.parent))

from phylo.ncbi_taxonomy import NCBITaxonomyClient, calculate_pairwise_distances
from phylo.timetree import TimeTreeClient, TimeTreeFallback

logging.basicConfig(level=logging.INFO, format='%(asctime)s - %(levelname)s - %(message)s')
logger = logging.getLogger(__name__)


class SharedPheromoneAnalyzer:
    """Analyzes phylogenetic distances for shared pheromones."""

    def __init__(self, data_dir: str = "data"):
        self.data_dir = Path(data_dir)
        self.data_dir.mkdir(exist_ok=True)

        self.ncbi_client = NCBITaxonomyClient(cache_dir=str(self.data_dir / "cache"))
        self.timetree_client = TimeTreeClient(cache_dir=str(self.data_dir / "cache"))

        self.pherobase_data = None
        self.shared_compounds = None

    def load_pherobase_data(self, filepath: str = None) -> Dict:
        """Load scraped Pherobase data."""
        if filepath is None:
            filepath = self.data_dir / 'pherobase_data.json'

        with open(filepath) as f:
            self.pherobase_data = json.load(f)

        logger.info(f"Loaded data for {len(self.pherobase_data.get('species', {}))} species")
        return self.pherobase_data

    def find_shared_compounds(self, min_species: int = 2) -> Dict[str, List[str]]:
        """
        Find compounds used by multiple species.

        Args:
            min_species: Minimum number of species to consider compound "shared"

        Returns:
            Dict mapping compound names to lists of species
        """
        if self.pherobase_data is None:
            raise ValueError("Load Pherobase data first with load_pherobase_data()")

        compounds_to_species = self.pherobase_data.get('compounds_to_species', {})

        self.shared_compounds = {
            compound: species_list
            for compound, species_list in compounds_to_species.items()
            if len(species_list) >= min_species
        }

        # Sort by number of species (descending)
        self.shared_compounds = dict(
            sorted(self.shared_compounds.items(), key=lambda x: len(x[1]), reverse=True)
        )

        logger.info(f"Found {len(self.shared_compounds)} compounds shared by {min_species}+ species")
        return self.shared_compounds

    def calculate_distances_for_compound(self, compound_name: str, species_list: List[str]) -> Dict:
        """
        Calculate all pairwise phylogenetic distances for species sharing a compound.

        Returns dict with:
        - compound: compound name
        - species_count: number of species
        - pairs: list of pairwise distance data
        - max_taxonomic_distance: maximum observed taxonomic distance
        - max_divergence_time: maximum observed divergence time
        - lca_distribution: distribution of LCA ranks
        """
        pairs = []
        lca_counts = defaultdict(int)

        species_pairs = list(combinations(species_list, 2))
        logger.info(f"Calculating {len(species_pairs)} pairwise distances for {compound_name}")

        for sp1, sp2 in species_pairs:
            pair_data = {
                'species1': sp1,
                'species2': sp2,
                'taxonomic_distance': None,
                'divergence_time_mya': None,
                'lca_rank': None,
                'lca_name': None
            }

            # Get taxonomic distance
            tax_dist = self.ncbi_client.calculate_taxonomic_distance(sp1, sp2)
            if tax_dist:
                pair_data['taxonomic_distance'] = tax_dist.get('path_length')
                pair_data['rank_distance'] = tax_dist.get('rank_distance')
                pair_data['lca_rank'] = tax_dist.get('lca_rank')
                pair_data['lca_name'] = tax_dist.get('lca_name')
                lca_counts[tax_dist.get('lca_rank', 'unknown')] += 1

            # Get divergence time from TimeTree
            div_time = self.timetree_client.get_divergence_time(sp1, sp2)
            if div_time:
                pair_data['divergence_time_mya'] = div_time.get('divergence_time_mya')
            elif tax_dist and tax_dist.get('lca_rank'):
                # Use fallback estimate based on taxonomy
                estimate = TimeTreeFallback.estimate_from_taxonomy(tax_dist['lca_rank'])
                if estimate:
                    pair_data['divergence_time_mya'] = estimate
                    pair_data['divergence_time_estimated'] = True

            pairs.append(pair_data)

        # Calculate summary statistics
        tax_distances = [p['taxonomic_distance'] for p in pairs if p['taxonomic_distance'] is not None]
        div_times = [p['divergence_time_mya'] for p in pairs if p['divergence_time_mya'] is not None]

        result = {
            'compound': compound_name,
            'species_count': len(species_list),
            'species_list': species_list,
            'pair_count': len(pairs),
            'pairs': pairs,
            'max_taxonomic_distance': max(tax_distances) if tax_distances else None,
            'mean_taxonomic_distance': sum(tax_distances) / len(tax_distances) if tax_distances else None,
            'max_divergence_time_mya': max(div_times) if div_times else None,
            'mean_divergence_time_mya': sum(div_times) / len(div_times) if div_times else None,
            'lca_distribution': dict(lca_counts)
        }

        return result

    def analyze_all_shared_compounds(self, max_compounds: int = None, min_species: int = 2) -> List[Dict]:
        """
        Analyze phylogenetic distances for all shared compounds.

        Args:
            max_compounds: Limit analysis to N most-shared compounds (None = all)
            min_species: Minimum species count to analyze

        Returns:
            List of analysis results for each compound
        """
        if self.shared_compounds is None:
            self.find_shared_compounds(min_species=min_species)

        compounds_to_analyze = list(self.shared_compounds.items())
        if max_compounds:
            compounds_to_analyze = compounds_to_analyze[:max_compounds]

        results = []
        total = len(compounds_to_analyze)

        for i, (compound, species_list) in enumerate(compounds_to_analyze):
            logger.info(f"Analyzing compound {i+1}/{total}: {compound} ({len(species_list)} species)")

            result = self.calculate_distances_for_compound(compound, species_list)
            results.append(result)

            # Save progress periodically
            if (i + 1) % 10 == 0:
                self._save_results(results, 'analysis_progress.json')

        # Save final results
        self._save_results(results, 'analysis_results.json')

        return results

    def _save_results(self, results: List[Dict], filename: str):
        """Save analysis results to JSON."""
        output_path = self.data_dir / filename
        with open(output_path, 'w') as f:
            json.dump(results, f, indent=2)
        logger.info(f"Saved results to {output_path}")

    def get_summary_statistics(self, results: List[Dict] = None) -> Dict:
        """Generate summary statistics from analysis results."""
        if results is None:
            results_file = self.data_dir / 'analysis_results.json'
            if not results_file.exists():
                raise ValueError("No results found. Run analysis first.")
            with open(results_file) as f:
                results = json.load(f)

        # Aggregate statistics
        all_max_distances = []
        all_max_times = []
        all_lca_ranks = defaultdict(int)
        compound_stats = []

        for r in results:
            if r['max_taxonomic_distance'] is not None:
                all_max_distances.append(r['max_taxonomic_distance'])
            if r['max_divergence_time_mya'] is not None:
                all_max_times.append(r['max_divergence_time_mya'])

            for rank, count in r.get('lca_distribution', {}).items():
                all_lca_ranks[rank] += count

            compound_stats.append({
                'compound': r['compound'],
                'species_count': r['species_count'],
                'max_tax_dist': r['max_taxonomic_distance'],
                'max_div_time': r['max_divergence_time_mya']
            })

        summary = {
            'total_compounds_analyzed': len(results),
            'total_pairs_analyzed': sum(r['pair_count'] for r in results),
            'taxonomic_distance': {
                'max': max(all_max_distances) if all_max_distances else None,
                'mean': sum(all_max_distances) / len(all_max_distances) if all_max_distances else None,
                'min': min(all_max_distances) if all_max_distances else None,
            },
            'divergence_time_mya': {
                'max': max(all_max_times) if all_max_times else None,
                'mean': sum(all_max_times) / len(all_max_times) if all_max_times else None,
                'min': min(all_max_times) if all_max_times else None,
            },
            'lca_rank_distribution': dict(all_lca_ranks),
            'top_compounds_by_phylo_reach': sorted(
                compound_stats,
                key=lambda x: x['max_div_time'] or 0,
                reverse=True
            )[:20]
        }

        return summary

    def find_extreme_cases(self, results: List[Dict] = None) -> Dict:
        """
        Find the most extreme cases of pheromone reuse across phylogenetic distance.

        Returns compounds with the highest phylogenetic "reach".
        """
        if results is None:
            results_file = self.data_dir / 'analysis_results.json'
            with open(results_file) as f:
                results = json.load(f)

        extreme_cases = {
            'highest_taxonomic_reach': [],
            'highest_divergence_time': [],
            'cross_order_sharing': [],
            'cross_family_sharing': []
        }

        for r in results:
            compound = r['compound']

            # Check for cross-order sharing
            if 'order' in r.get('lca_distribution', {}):
                extreme_cases['cross_order_sharing'].append({
                    'compound': compound,
                    'species_count': r['species_count'],
                    'pairs_at_order_level': r['lca_distribution']['order']
                })

            # Check for cross-family sharing
            if 'family' in r.get('lca_distribution', {}):
                extreme_cases['cross_family_sharing'].append({
                    'compound': compound,
                    'species_count': r['species_count'],
                    'pairs_at_family_level': r['lca_distribution']['family']
                })

            if r['max_divergence_time_mya']:
                extreme_cases['highest_divergence_time'].append({
                    'compound': compound,
                    'max_divergence_time_mya': r['max_divergence_time_mya'],
                    'species_count': r['species_count']
                })

            if r['max_taxonomic_distance']:
                extreme_cases['highest_taxonomic_reach'].append({
                    'compound': compound,
                    'max_taxonomic_distance': r['max_taxonomic_distance'],
                    'species_count': r['species_count']
                })

        # Sort each category
        for key in extreme_cases:
            if extreme_cases[key]:
                sort_key = list(extreme_cases[key][0].keys())[1]  # Second key is the metric
                extreme_cases[key] = sorted(
                    extreme_cases[key],
                    key=lambda x: x.get(sort_key, 0) or 0,
                    reverse=True
                )[:20]

        return extreme_cases


def main():
    """Run the shared pheromone analysis."""
    import argparse

    parser = argparse.ArgumentParser(description='Analyze phylogenetic distances for shared pheromones')
    parser.add_argument('--data-dir', default='data', help='Directory with Pherobase data')
    parser.add_argument('--max-compounds', type=int, default=None, help='Limit to N compounds')
    parser.add_argument('--min-species', type=int, default=2, help='Minimum species per compound')
    parser.add_argument('--summary-only', action='store_true', help='Just print summary of existing results')

    args = parser.parse_args()

    analyzer = SharedPheromoneAnalyzer(data_dir=args.data_dir)

    if args.summary_only:
        summary = analyzer.get_summary_statistics()
        extreme = analyzer.find_extreme_cases()

        print("\n" + "=" * 70)
        print("SHARED PHEROMONE ANALYSIS SUMMARY")
        print("=" * 70)

        print(f"\nTotal compounds analyzed: {summary['total_compounds_analyzed']}")
        print(f"Total species pairs analyzed: {summary['total_pairs_analyzed']}")

        print("\nPhylogenetic Distance Statistics:")
        print(f"  Max taxonomic distance: {summary['taxonomic_distance']['max']}")
        print(f"  Mean taxonomic distance: {summary['taxonomic_distance']['mean']:.2f}" if summary['taxonomic_distance']['mean'] else "  Mean: N/A")

        print(f"\n  Max divergence time: {summary['divergence_time_mya']['max']:.1f} Ma" if summary['divergence_time_mya']['max'] else "  Max divergence time: N/A")
        print(f"  Mean divergence time: {summary['divergence_time_mya']['mean']:.1f} Ma" if summary['divergence_time_mya']['mean'] else "  Mean divergence time: N/A")

        print("\nLCA Rank Distribution:")
        for rank, count in sorted(summary['lca_rank_distribution'].items(), key=lambda x: x[1], reverse=True):
            print(f"  {rank}: {count}")

        print("\n" + "-" * 70)
        print("EXTREME CASES - Highest Divergence Times")
        print("-" * 70)
        for case in extreme['highest_divergence_time'][:10]:
            print(f"  {case['compound']}: {case['max_divergence_time_mya']:.1f} Ma ({case['species_count']} species)")

        print("\n" + "-" * 70)
        print("CROSS-ORDER PHEROMONE SHARING")
        print("-" * 70)
        for case in extreme['cross_order_sharing'][:10]:
            print(f"  {case['compound']}: {case['pairs_at_order_level']} cross-order pairs")

    else:
        # Run full analysis
        analyzer.load_pherobase_data()
        results = analyzer.analyze_all_shared_compounds(
            max_compounds=args.max_compounds,
            min_species=args.min_species
        )

        summary = analyzer.get_summary_statistics(results)
        extreme = analyzer.find_extreme_cases(results)

        # Save summary
        with open(analyzer.data_dir / 'analysis_summary.json', 'w') as f:
            json.dump({'summary': summary, 'extreme_cases': extreme}, f, indent=2)

        print(f"\nAnalysis complete! Results saved to {analyzer.data_dir}")
        print(f"Analyzed {len(results)} compounds")


if __name__ == '__main__':
    main()
