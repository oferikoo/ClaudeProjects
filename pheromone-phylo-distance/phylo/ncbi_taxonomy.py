"""
NCBI Taxonomy Distance Calculator
Calculates taxonomic distance between species using NCBI's Taxonomy database.
"""

import requests
import time
import json
import re
from pathlib import Path
from typing import Dict, List, Optional, Tuple
from dataclasses import dataclass
import logging

logging.basicConfig(level=logging.INFO, format='%(asctime)s - %(levelname)s - %(message)s')
logger = logging.getLogger(__name__)

# NCBI E-utilities base URL
EUTILS_BASE = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"

# Taxonomic rank hierarchy (lower index = more specific)
RANK_HIERARCHY = [
    'species', 'subgenus', 'genus', 'subtribe', 'tribe', 'subfamily',
    'family', 'superfamily', 'infraorder', 'suborder', 'order',
    'superorder', 'infraclass', 'subclass', 'class', 'superclass',
    'subphylum', 'phylum', 'superphylum', 'subkingdom', 'kingdom', 'superkingdom'
]

RANK_TO_INDEX = {rank: i for i, rank in enumerate(RANK_HIERARCHY)}


@dataclass
class TaxonomyInfo:
    """Taxonomy information for a species"""
    taxid: int
    scientific_name: str
    rank: str
    lineage: List[Dict]  # List of {name, rank, taxid}
    lineage_names: List[str]
    lineage_ranks: List[str]


class NCBITaxonomyClient:
    """Client for NCBI Taxonomy database queries."""

    def __init__(self, email: str = "user@example.com", delay: float = 0.34, cache_dir: str = "data/cache"):
        """
        Initialize NCBI client.

        Args:
            email: Email for NCBI (required by their API guidelines)
            delay: Minimum delay between requests (NCBI allows 3/sec without API key)
            cache_dir: Directory to cache taxonomy lookups
        """
        self.email = email
        self.delay = delay
        self.cache_dir = Path(cache_dir)
        self.cache_dir.mkdir(parents=True, exist_ok=True)

        self.session = requests.Session()
        self.cache: Dict[str, TaxonomyInfo] = {}
        self._load_cache()

    def _load_cache(self):
        """Load cached taxonomy data."""
        cache_file = self.cache_dir / 'ncbi_taxonomy_cache.json'
        if cache_file.exists():
            with open(cache_file) as f:
                data = json.load(f)
                for name, info in data.items():
                    self.cache[name] = TaxonomyInfo(**info)
            logger.info(f"Loaded {len(self.cache)} cached taxonomy entries")

    def _save_cache(self):
        """Save taxonomy cache to disk."""
        cache_file = self.cache_dir / 'ncbi_taxonomy_cache.json'
        data = {}
        for name, info in self.cache.items():
            data[name] = {
                'taxid': info.taxid,
                'scientific_name': info.scientific_name,
                'rank': info.rank,
                'lineage': info.lineage,
                'lineage_names': info.lineage_names,
                'lineage_ranks': info.lineage_ranks
            }
        with open(cache_file, 'w') as f:
            json.dump(data, f, indent=2)

    def search_taxid(self, species_name: str) -> Optional[int]:
        """Search for a taxid by species name."""
        time.sleep(self.delay)

        # Clean up species name
        species_name = species_name.strip()

        url = f"{EUTILS_BASE}/esearch.fcgi"
        params = {
            'db': 'taxonomy',
            'term': species_name,
            'email': self.email,
            'retmode': 'json'
        }

        try:
            response = self.session.get(url, params=params, timeout=30)
            response.raise_for_status()
            data = response.json()

            id_list = data.get('esearchresult', {}).get('idlist', [])
            if id_list:
                return int(id_list[0])

            # Try searching with just genus species (no subspecies)
            parts = species_name.split()
            if len(parts) > 2:
                binomial = ' '.join(parts[:2])
                params['term'] = binomial
                time.sleep(self.delay)
                response = self.session.get(url, params=params, timeout=30)
                data = response.json()
                id_list = data.get('esearchresult', {}).get('idlist', [])
                if id_list:
                    return int(id_list[0])

            return None

        except Exception as e:
            logger.error(f"Error searching for {species_name}: {e}")
            return None

    def get_taxonomy_info(self, taxid: int) -> Optional[TaxonomyInfo]:
        """Get full taxonomy information for a taxid."""
        time.sleep(self.delay)

        url = f"{EUTILS_BASE}/efetch.fcgi"
        params = {
            'db': 'taxonomy',
            'id': taxid,
            'email': self.email,
            'retmode': 'xml'
        }

        try:
            response = self.session.get(url, params=params, timeout=30)
            response.raise_for_status()

            # Parse XML response
            from xml.etree import ElementTree as ET
            root = ET.fromstring(response.text)

            taxon = root.find('.//Taxon')
            if taxon is None:
                return None

            scientific_name = taxon.findtext('ScientificName', '')
            rank = taxon.findtext('Rank', '')

            # Extract lineage
            lineage = []
            lineage_names = []
            lineage_ranks = []

            lineage_ex = taxon.find('.//LineageEx')
            if lineage_ex:
                for tax in lineage_ex.findall('Taxon'):
                    lin_taxid = int(tax.findtext('TaxId', '0'))
                    lin_name = tax.findtext('ScientificName', '')
                    lin_rank = tax.findtext('Rank', '')

                    lineage.append({
                        'taxid': lin_taxid,
                        'name': lin_name,
                        'rank': lin_rank
                    })
                    lineage_names.append(lin_name)
                    lineage_ranks.append(lin_rank)

            return TaxonomyInfo(
                taxid=taxid,
                scientific_name=scientific_name,
                rank=rank,
                lineage=lineage,
                lineage_names=lineage_names,
                lineage_ranks=lineage_ranks
            )

        except Exception as e:
            logger.error(f"Error fetching taxonomy for taxid {taxid}: {e}")
            return None

    def get_species_taxonomy(self, species_name: str) -> Optional[TaxonomyInfo]:
        """Get full taxonomy for a species by name."""
        # Check cache first
        if species_name in self.cache:
            return self.cache[species_name]

        # Search for taxid
        taxid = self.search_taxid(species_name)
        if taxid is None:
            logger.warning(f"Could not find taxid for: {species_name}")
            return None

        # Get full taxonomy
        info = self.get_taxonomy_info(taxid)
        if info:
            self.cache[species_name] = info
            self._save_cache()

        return info

    def find_common_ancestor(self, tax1: TaxonomyInfo, tax2: TaxonomyInfo) -> Tuple[Optional[Dict], int, int]:
        """
        Find the most recent common ancestor of two species.

        Returns:
            Tuple of (common_ancestor_info, depth1, depth2)
            where depth is the number of taxonomic levels from each species to the ancestor
        """
        # Build sets of lineage taxids for quick lookup
        lineage1_ids = {item['taxid']: i for i, item in enumerate(tax1.lineage)}
        lineage2_ids = {item['taxid']: i for i, item in enumerate(tax2.lineage)}

        # Find first common ancestor (starting from more specific to more general)
        for i, item in enumerate(reversed(tax1.lineage)):
            if item['taxid'] in lineage2_ids:
                depth1 = len(tax1.lineage) - i
                depth2 = lineage2_ids[item['taxid']] + 1
                return item, depth1, depth2

        return None, len(tax1.lineage), len(tax2.lineage)

    def calculate_taxonomic_distance(self, species1: str, species2: str) -> Optional[Dict]:
        """
        Calculate taxonomic distance between two species.

        Returns dictionary with:
        - rank_distance: Sum of ranks traversed from each species to common ancestor
        - lca_rank: Rank of the lowest common ancestor
        - lca_name: Name of the lowest common ancestor
        - path_length: Total path length (depth1 + depth2)
        """
        tax1 = self.get_species_taxonomy(species1)
        tax2 = self.get_species_taxonomy(species2)

        if tax1 is None or tax2 is None:
            return None

        lca, depth1, depth2 = self.find_common_ancestor(tax1, tax2)

        if lca is None:
            return {
                'species1': species1,
                'species2': species2,
                'lca_rank': 'unknown',
                'lca_name': 'unknown',
                'path_length': depth1 + depth2,
                'rank_distance': None,
                'lineage1': tax1.lineage_names,
                'lineage2': tax2.lineage_names
            }

        # Calculate rank-based distance
        lca_rank = lca.get('rank', 'no rank')
        rank_idx = RANK_TO_INDEX.get(lca_rank, len(RANK_HIERARCHY))

        return {
            'species1': species1,
            'species2': species2,
            'lca_rank': lca_rank,
            'lca_name': lca.get('name', ''),
            'lca_taxid': lca.get('taxid'),
            'path_length': depth1 + depth2,
            'rank_distance': rank_idx,  # Higher = more distant
            'depth1': depth1,
            'depth2': depth2,
            'lineage1': tax1.lineage_names,
            'lineage2': tax2.lineage_names
        }

    def batch_species_lookup(self, species_list: List[str]) -> Dict[str, Optional[TaxonomyInfo]]:
        """Look up taxonomy for multiple species."""
        results = {}
        total = len(species_list)

        for i, species in enumerate(species_list):
            if i % 10 == 0:
                logger.info(f"Processing species {i+1}/{total}")

            results[species] = self.get_species_taxonomy(species)

        return results


def calculate_pairwise_distances(species_list: List[str], client: NCBITaxonomyClient = None) -> List[Dict]:
    """
    Calculate all pairwise taxonomic distances for a list of species.

    Args:
        species_list: List of species names
        client: NCBI client (will create one if not provided)

    Returns:
        List of distance dictionaries
    """
    if client is None:
        client = NCBITaxonomyClient()

    # First, get taxonomy for all species
    logger.info(f"Looking up taxonomy for {len(species_list)} species...")
    taxonomies = client.batch_species_lookup(species_list)

    # Filter to species with valid taxonomy
    valid_species = [s for s, t in taxonomies.items() if t is not None]
    logger.info(f"Found taxonomy for {len(valid_species)}/{len(species_list)} species")

    # Calculate pairwise distances
    distances = []
    total_pairs = len(valid_species) * (len(valid_species) - 1) // 2
    pair_count = 0

    for i, sp1 in enumerate(valid_species):
        for sp2 in valid_species[i+1:]:
            pair_count += 1
            if pair_count % 100 == 0:
                logger.info(f"Calculating distance {pair_count}/{total_pairs}")

            dist = client.calculate_taxonomic_distance(sp1, sp2)
            if dist:
                distances.append(dist)

    return distances


def main():
    """Test the NCBI taxonomy client."""
    client = NCBITaxonomyClient()

    # Test with some example species
    test_species = [
        "Apis mellifera",
        "Apis cerana",
        "Bombus terrestris",
        "Drosophila melanogaster"
    ]

    print("Testing NCBI Taxonomy Client")
    print("=" * 60)

    for species in test_species:
        info = client.get_species_taxonomy(species)
        if info:
            print(f"\n{species}:")
            print(f"  TaxID: {info.taxid}")
            print(f"  Rank: {info.rank}")
            print(f"  Lineage: {' > '.join(info.lineage_names[-5:])}")

    print("\n" + "=" * 60)
    print("Testing pairwise distances:")

    for i, sp1 in enumerate(test_species):
        for sp2 in test_species[i+1:]:
            dist = client.calculate_taxonomic_distance(sp1, sp2)
            if dist:
                print(f"\n{sp1} <-> {sp2}:")
                print(f"  LCA: {dist['lca_name']} ({dist['lca_rank']})")
                print(f"  Path length: {dist['path_length']}")
                print(f"  Rank distance: {dist['rank_distance']}")


if __name__ == '__main__':
    main()
