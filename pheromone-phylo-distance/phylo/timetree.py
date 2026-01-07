"""
TimeTree Divergence Time Calculator
Fetches evolutionary divergence times from TimeTree.org database.
"""

import requests
import time
import json
import re
from pathlib import Path
from typing import Dict, List, Optional, Tuple
import logging

logging.basicConfig(level=logging.INFO, format='%(asctime)s - %(levelname)s - %(message)s')
logger = logging.getLogger(__name__)

# TimeTree API endpoint
TIMETREE_API = "http://timetree.org/api"


class TimeTreeClient:
    """Client for TimeTree.org divergence time queries."""

    def __init__(self, delay: float = 0.5, cache_dir: str = "data/cache"):
        """
        Initialize TimeTree client.

        Args:
            delay: Delay between requests
            cache_dir: Directory to cache results
        """
        self.delay = delay
        self.cache_dir = Path(cache_dir)
        self.cache_dir.mkdir(parents=True, exist_ok=True)

        self.session = requests.Session()
        self.cache: Dict[str, Dict] = {}
        self._load_cache()

    def _load_cache(self):
        """Load cached divergence times."""
        cache_file = self.cache_dir / 'timetree_cache.json'
        if cache_file.exists():
            with open(cache_file) as f:
                self.cache = json.load(f)
            logger.info(f"Loaded {len(self.cache)} cached TimeTree entries")

    def _save_cache(self):
        """Save cache to disk."""
        cache_file = self.cache_dir / 'timetree_cache.json'
        with open(cache_file, 'w') as f:
            json.dump(self.cache, f, indent=2)

    def _make_cache_key(self, species1: str, species2: str) -> str:
        """Create a consistent cache key for a species pair."""
        # Sort to ensure consistent key regardless of order
        pair = tuple(sorted([species1.lower().strip(), species2.lower().strip()]))
        return f"{pair[0]}|{pair[1]}"

    def _clean_species_name(self, name: str) -> str:
        """Clean species name for API query."""
        # Remove subspecies, keep just genus + species
        parts = name.strip().split()
        if len(parts) >= 2:
            return f"{parts[0]} {parts[1]}"
        return name.strip()

    def get_taxon_id(self, species_name: str) -> Optional[int]:
        """Get TimeTree taxon ID for a species."""
        time.sleep(self.delay)

        species_name = self._clean_species_name(species_name)

        try:
            # Try searching for the taxon
            url = f"{TIMETREE_API}/taxon/{species_name.replace(' ', '%20')}"
            response = self.session.get(url, timeout=30)

            if response.status_code == 200:
                data = response.json()
                if isinstance(data, list) and len(data) > 0:
                    return data[0].get('taxon_id')
                elif isinstance(data, dict):
                    return data.get('taxon_id')

            return None

        except Exception as e:
            logger.error(f"Error getting taxon ID for {species_name}: {e}")
            return None

    def get_divergence_time(self, species1: str, species2: str) -> Optional[Dict]:
        """
        Get divergence time between two species in millions of years (Ma).

        Returns dict with:
        - divergence_time: Estimated divergence time in Ma
        - ci_low: Lower confidence interval
        - ci_high: Upper confidence interval
        - studies: Number of studies used
        """
        # Check cache
        cache_key = self._make_cache_key(species1, species2)
        if cache_key in self.cache:
            return self.cache[cache_key]

        time.sleep(self.delay)

        species1_clean = self._clean_species_name(species1)
        species2_clean = self._clean_species_name(species2)

        try:
            # Use the pairwise divergence endpoint
            url = f"{TIMETREE_API}/pairwise/{species1_clean.replace(' ', '%20')}/{species2_clean.replace(' ', '%20')}"
            response = self.session.get(url, timeout=30)

            if response.status_code == 200:
                data = response.json()

                result = {
                    'species1': species1,
                    'species2': species2,
                    'divergence_time_mya': data.get('adjusted_time') or data.get('time'),
                    'ci_low': data.get('ci_low'),
                    'ci_high': data.get('ci_high'),
                    'studies': data.get('studies', 0),
                    'raw_response': data
                }

                # Cache the result
                self.cache[cache_key] = result
                self._save_cache()

                return result

            elif response.status_code == 404:
                # Try genus-level lookup
                genus1 = species1_clean.split()[0]
                genus2 = species2_clean.split()[0]

                if genus1 != species1_clean.split()[0] or genus2 != species2_clean.split()[0]:
                    return self._get_genus_divergence(genus1, genus2, species1, species2)

                logger.warning(f"No divergence data for {species1} <-> {species2}")
                return None

            else:
                logger.warning(f"TimeTree API returned {response.status_code} for {species1} <-> {species2}")
                return None

        except Exception as e:
            logger.error(f"Error getting divergence time for {species1} <-> {species2}: {e}")
            return None

    def _get_genus_divergence(self, genus1: str, genus2: str, species1: str, species2: str) -> Optional[Dict]:
        """Fallback to genus-level divergence if species not found."""
        time.sleep(self.delay)

        try:
            url = f"{TIMETREE_API}/pairwise/{genus1}/{genus2}"
            response = self.session.get(url, timeout=30)

            if response.status_code == 200:
                data = response.json()

                result = {
                    'species1': species1,
                    'species2': species2,
                    'divergence_time_mya': data.get('adjusted_time') or data.get('time'),
                    'ci_low': data.get('ci_low'),
                    'ci_high': data.get('ci_high'),
                    'studies': data.get('studies', 0),
                    'level': 'genus',  # Indicate this is genus-level estimate
                    'raw_response': data
                }

                return result

        except Exception as e:
            logger.error(f"Error getting genus divergence: {e}")

        return None

    def batch_divergence_times(self, species_pairs: List[Tuple[str, str]]) -> List[Dict]:
        """
        Get divergence times for multiple species pairs.

        Args:
            species_pairs: List of (species1, species2) tuples

        Returns:
            List of divergence time dictionaries
        """
        results = []
        total = len(species_pairs)

        for i, (sp1, sp2) in enumerate(species_pairs):
            if i % 10 == 0:
                logger.info(f"Processing pair {i+1}/{total}")

            result = self.get_divergence_time(sp1, sp2)
            if result:
                results.append(result)

        return results


class TimeTreeFallback:
    """
    Fallback estimator when TimeTree doesn't have specific species.
    Uses average divergence times for taxonomic ranks.
    """

    # Average divergence times (in Ma) for different taxonomic levels
    # Based on literature estimates for insects/arthropods
    RANK_DIVERGENCE_ESTIMATES = {
        'species': 2,        # Congeneric species typically diverged 1-5 Ma
        'subgenus': 5,
        'genus': 15,         # Congeric genera ~10-20 Ma
        'subtribe': 25,
        'tribe': 35,
        'subfamily': 50,
        'family': 80,        # Family-level ~50-100 Ma
        'superfamily': 120,
        'infraorder': 150,
        'suborder': 180,
        'order': 250,        # Orders diverged ~200-300 Ma for insects
        'superorder': 300,
        'class': 400,
        'phylum': 550,       # Phyla diverged in Cambrian ~500-600 Ma
    }

    @classmethod
    def estimate_from_taxonomy(cls, lca_rank: str) -> Optional[float]:
        """
        Estimate divergence time based on lowest common ancestor rank.

        Args:
            lca_rank: Taxonomic rank of the lowest common ancestor

        Returns:
            Estimated divergence time in Ma
        """
        return cls.RANK_DIVERGENCE_ESTIMATES.get(lca_rank.lower())


def main():
    """Test the TimeTree client."""
    client = TimeTreeClient()

    # Test pairs
    test_pairs = [
        ("Apis mellifera", "Apis cerana"),
        ("Apis mellifera", "Bombus terrestris"),
        ("Drosophila melanogaster", "Apis mellifera"),
        ("Homo sapiens", "Mus musculus")
    ]

    print("Testing TimeTree Client")
    print("=" * 60)

    for sp1, sp2 in test_pairs:
        result = client.get_divergence_time(sp1, sp2)
        if result:
            print(f"\n{sp1} <-> {sp2}:")
            print(f"  Divergence time: {result['divergence_time_mya']:.1f} Ma")
            if result.get('ci_low') and result.get('ci_high'):
                print(f"  95% CI: [{result['ci_low']:.1f} - {result['ci_high']:.1f}] Ma")
            print(f"  Studies: {result.get('studies', 'N/A')}")
        else:
            print(f"\n{sp1} <-> {sp2}: No data available")

            # Try fallback
            print("  (Would need NCBI taxonomy for rank-based estimate)")


if __name__ == '__main__':
    main()
