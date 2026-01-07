#!/usr/bin/env python3
"""
Pheromone Phylogenetic Distance Analysis

This tool analyzes the relationship between pheromone sharing and phylogenetic
distance across species. It scrapes the Pherobase database for pheromone-species
mappings, then calculates phylogenetic distances for species that share the same
pheromone compounds.

Key questions this analysis addresses:
1. How phylogenetically distant can two species be while using the same pheromone?
2. What is the distribution of "phylogenetic reach" for pheromone compounds?
3. Are there patterns of convergent evolution or conservation in pheromone use?

Usage:
    python main.py scrape      # Scrape Pherobase (takes several hours)
    python main.py analyze     # Analyze shared pheromones
    python main.py visualize   # Generate visualizations
    python main.py all         # Run entire pipeline
"""

import argparse
import sys
from pathlib import Path

# Add project root to path
sys.path.insert(0, str(Path(__file__).parent))


def run_scraper(args):
    """Run the Pherobase scraper."""
    from scraper.pherobase_scraper import PherobaseScraper

    print("\n" + "=" * 70)
    print("PHEROBASE SCRAPER")
    print("=" * 70)
    print("\nThis will scrape pheromone-species data from pherobase.com")
    print("Estimated time: Several hours (be respectful of their servers!)")
    print("Progress will be saved periodically.\n")

    scraper = PherobaseScraper(delay=args.delay, data_dir=args.data_dir)

    if args.test:
        print("Running in TEST mode - only scraping sample data\n")
        # Test with one genus
        from scraper.pherobase_scraper import BASE_URL
        test_url = f"{BASE_URL}/database/genus/genus-Apis.php"
        species_urls = scraper.get_species_from_genus(test_url)
        print(f"Found {len(species_urls)} species in genus Apis")

        if species_urls:
            for url in species_urls[:3]:  # Test first 3 species
                data = scraper.parse_species_page(url)
                if data:
                    print(f"  {data.species_name}: {len(data.compounds)} compounds")
    else:
        data = scraper.scrape_all()
        shared = scraper.get_shared_compounds(data)

        print(f"\nScraping complete!")
        print(f"Total species: {len(data['species'])}")
        print(f"Total compounds: {len(data['compounds_to_species'])}")
        print(f"Compounds shared by 2+ species: {len(shared)}")


def run_analysis(args):
    """Run the phylogenetic distance analysis."""
    from analysis.shared_pheromone_analysis import SharedPheromoneAnalyzer

    print("\n" + "=" * 70)
    print("PHYLOGENETIC DISTANCE ANALYSIS")
    print("=" * 70)

    analyzer = SharedPheromoneAnalyzer(data_dir=args.data_dir)

    # Load data
    try:
        analyzer.load_pherobase_data()
    except FileNotFoundError:
        print("\nError: No Pherobase data found!")
        print("Run 'python main.py scrape' first, or provide a data file.")
        return

    # Find shared compounds
    shared = analyzer.find_shared_compounds(min_species=args.min_species)

    print(f"\nFound {len(shared)} compounds shared by {args.min_species}+ species")
    print(f"\nTop 10 most-shared compounds:")
    for i, (compound, species) in enumerate(list(shared.items())[:10]):
        print(f"  {i+1}. {compound}: {len(species)} species")

    # Run analysis
    print(f"\nAnalyzing phylogenetic distances...")
    print(f"(This involves NCBI Taxonomy and TimeTree API calls)\n")

    results = analyzer.analyze_all_shared_compounds(
        max_compounds=args.max_compounds,
        min_species=args.min_species
    )

    # Print summary
    summary = analyzer.get_summary_statistics(results)
    extreme = analyzer.find_extreme_cases(results)

    print("\n" + "=" * 70)
    print("ANALYSIS SUMMARY")
    print("=" * 70)

    print(f"\nCompounds analyzed: {summary['total_compounds_analyzed']}")
    print(f"Species pairs compared: {summary['total_pairs_analyzed']}")

    if summary['divergence_time_mya']['max']:
        print(f"\nMaximum divergence time: {summary['divergence_time_mya']['max']:.1f} Ma")
        print(f"Mean max divergence time: {summary['divergence_time_mya']['mean']:.1f} Ma")

    print("\nLCA Rank Distribution:")
    for rank, count in sorted(summary['lca_rank_distribution'].items(),
                             key=lambda x: x[1], reverse=True)[:10]:
        print(f"  {rank}: {count}")

    if extreme['highest_divergence_time']:
        print("\nTop 5 Compounds by Phylogenetic Reach:")
        for case in extreme['highest_divergence_time'][:5]:
            print(f"  {case['compound']}: {case['max_divergence_time_mya']:.1f} Ma")


def run_visualization(args):
    """Generate visualizations."""
    from analysis.visualize import PheromoneVisualizer

    print("\n" + "=" * 70)
    print("GENERATING VISUALIZATIONS")
    print("=" * 70)

    visualizer = PheromoneVisualizer(data_dir=args.data_dir, output_dir=args.output_dir)

    try:
        visualizer.load_results()
    except FileNotFoundError:
        print("\nError: No analysis results found!")
        print("Run 'python main.py analyze' first.")
        return

    visualizer.create_all_visualizations()

    print(f"\nVisualizations saved to: {args.output_dir}/")


def run_demo(args):
    """Run a demonstration with sample data."""
    print("\n" + "=" * 70)
    print("DEMO MODE")
    print("=" * 70)
    print("\nThis demo shows how the analysis works with example data.")

    # Test NCBI Taxonomy
    print("\n--- NCBI Taxonomy Distance ---")
    from phylo.ncbi_taxonomy import NCBITaxonomyClient

    client = NCBITaxonomyClient(cache_dir=f"{args.data_dir}/cache")

    test_pairs = [
        ("Apis mellifera", "Apis cerana"),
        ("Apis mellifera", "Bombus terrestris"),
        ("Bombyx mori", "Drosophila melanogaster")
    ]

    for sp1, sp2 in test_pairs:
        print(f"\n{sp1} <-> {sp2}:")
        dist = client.calculate_taxonomic_distance(sp1, sp2)
        if dist:
            print(f"  LCA: {dist['lca_name']} ({dist['lca_rank']})")
            print(f"  Path length: {dist['path_length']}")

    # Test TimeTree
    print("\n\n--- TimeTree Divergence Times ---")
    from phylo.timetree import TimeTreeClient

    tt_client = TimeTreeClient(cache_dir=f"{args.data_dir}/cache")

    for sp1, sp2 in test_pairs:
        print(f"\n{sp1} <-> {sp2}:")
        result = tt_client.get_divergence_time(sp1, sp2)
        if result and result.get('divergence_time_mya'):
            print(f"  Divergence time: {result['divergence_time_mya']:.1f} Ma")
        else:
            print("  No data available")


def main():
    parser = argparse.ArgumentParser(
        description='Analyze phylogenetic distances for shared pheromones',
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=__doc__
    )

    parser.add_argument('command', choices=['scrape', 'analyze', 'visualize', 'all', 'demo'],
                       help='Command to run')
    parser.add_argument('--data-dir', default='data', help='Directory for data files')
    parser.add_argument('--output-dir', default='output', help='Directory for output files')
    parser.add_argument('--delay', type=float, default=1.5, help='Delay between web requests (seconds)')
    parser.add_argument('--min-species', type=int, default=2, help='Minimum species per compound')
    parser.add_argument('--max-compounds', type=int, default=None, help='Limit compounds to analyze')
    parser.add_argument('--test', action='store_true', help='Run in test mode (limited scraping)')

    args = parser.parse_args()

    # Ensure directories exist
    Path(args.data_dir).mkdir(exist_ok=True)
    Path(args.output_dir).mkdir(exist_ok=True)

    if args.command == 'scrape':
        run_scraper(args)
    elif args.command == 'analyze':
        run_analysis(args)
    elif args.command == 'visualize':
        run_visualization(args)
    elif args.command == 'demo':
        run_demo(args)
    elif args.command == 'all':
        print("\nRunning full pipeline: scrape -> analyze -> visualize")
        print("=" * 70)
        run_scraper(args)
        run_analysis(args)
        run_visualization(args)


if __name__ == '__main__':
    main()
