"""
Pherobase Scraper
Extracts pheromone-species mappings from pherobase.com
"""

import requests
from bs4 import BeautifulSoup
import json
import time
import re
from pathlib import Path
from typing import Dict, List, Set, Optional
from dataclasses import dataclass, asdict
from urllib.parse import urljoin
import logging

logging.basicConfig(level=logging.INFO, format='%(asctime)s - %(levelname)s - %(message)s')
logger = logging.getLogger(__name__)

BASE_URL = "https://www.pherobase.com"

# Request headers to avoid 403 blocks
HEADERS = {
    'User-Agent': 'Mozilla/5.0 (Windows NT 10.0; Win64; x64) AppleWebKit/537.36 (KHTML, like Gecko) Chrome/120.0.0.0 Safari/537.36',
    'Accept': 'text/html,application/xhtml+xml,application/xml;q=0.9,image/webp,*/*;q=0.8',
    'Accept-Language': 'en-US,en;q=0.5',
    'Connection': 'keep-alive',
    'Upgrade-Insecure-Requests': '1',
}

@dataclass
class PheromoneRecord:
    """A single pheromone compound associated with a species"""
    compound_name: str
    cas_number: Optional[str]
    species_name: str
    genus: str
    family: Optional[str]
    order: Optional[str]
    function: Optional[str]  # e.g., "sex pheromone", "alarm pheromone"

@dataclass
class SpeciesData:
    """All pheromone data for a species"""
    species_name: str
    genus: str
    family: Optional[str]
    order: Optional[str]
    common_name: Optional[str]
    compounds: List[Dict]


class PherobaseScraper:
    def __init__(self, delay: float = 1.0, data_dir: str = "data"):
        """
        Initialize scraper with rate limiting delay.

        Args:
            delay: Seconds to wait between requests (be respectful!)
            data_dir: Directory to save scraped data
        """
        self.delay = delay
        self.data_dir = Path(data_dir)
        self.data_dir.mkdir(exist_ok=True)
        self.session = requests.Session()
        self.session.headers.update(HEADERS)

        # Track progress
        self.scraped_species: Set[str] = set()
        self.failed_urls: List[str] = []

    def _get_page(self, url: str) -> Optional[BeautifulSoup]:
        """Fetch a page and return parsed BeautifulSoup, with rate limiting."""
        try:
            time.sleep(self.delay)
            response = self.session.get(url, timeout=30)
            response.raise_for_status()
            return BeautifulSoup(response.text, 'html.parser')
        except requests.RequestException as e:
            logger.error(f"Failed to fetch {url}: {e}")
            self.failed_urls.append(url)
            return None

    def get_genus_list(self) -> List[str]:
        """Get list of all genus page URLs from alphabetical index."""
        genus_urls = []

        # Iterate through alphabetical pages A-Z
        for letter in 'ABCDEFGHIJKLMNOPQRSTUVWXYZ':
            url = f"{BASE_URL}/database/genus/genus-{letter}.php"
            logger.info(f"Fetching genus list for letter {letter}")

            soup = self._get_page(url)
            if not soup:
                continue

            # Find all genus links on the page
            # Pattern: /database/genus/genus-{GenusName}.php
            for link in soup.find_all('a', href=True):
                href = link['href']
                if '/database/genus/genus-' in href and href != f'/database/genus/genus-{letter}.php':
                    full_url = urljoin(BASE_URL, href)
                    if full_url not in genus_urls:
                        genus_urls.append(full_url)

        logger.info(f"Found {len(genus_urls)} genus pages")
        return genus_urls

    def get_species_from_genus(self, genus_url: str) -> List[str]:
        """Get all species page URLs from a genus page."""
        species_urls = []

        soup = self._get_page(genus_url)
        if not soup:
            return species_urls

        # Find species links - pattern: /database/species/species-{Genus}-{species}.php
        for link in soup.find_all('a', href=True):
            href = link['href']
            if '/database/species/species-' in href:
                full_url = urljoin(BASE_URL, href)
                if full_url not in species_urls:
                    species_urls.append(full_url)

        return species_urls

    def parse_species_page(self, species_url: str) -> Optional[SpeciesData]:
        """Parse a species page to extract pheromone compounds."""
        soup = self._get_page(species_url)
        if not soup:
            return None

        # Extract species name from URL
        match = re.search(r'species-([^.]+)\.php', species_url)
        if not match:
            return None

        species_slug = match.group(1)
        parts = species_slug.split('-')
        genus = parts[0] if parts else ""
        species_epithet = '-'.join(parts[1:]) if len(parts) > 1 else ""
        species_name = f"{genus} {species_epithet}".replace('-', ' ')

        # Extract taxonomic info from page
        family = None
        order = None
        common_name = None

        # Look for taxonomic info in the page
        page_text = soup.get_text()

        # Try to find order and family
        order_match = re.search(r'Order:\s*([A-Za-z]+)', page_text)
        if order_match:
            order = order_match.group(1)

        family_match = re.search(r'Family:\s*([A-Za-z]+)', page_text)
        if family_match:
            family = family_match.group(1)

        # Extract compounds from tables
        compounds = []

        # Find all tables that might contain compound data
        tables = soup.find_all('table')

        for table in tables:
            rows = table.find_all('tr')
            for row in rows:
                cells = row.find_all(['td', 'th'])

                # Look for compound information
                row_text = row.get_text()

                # Try to extract compound names - they're often linked
                for link in row.find_all('a', href=True):
                    href = link['href']
                    if '/database/compound/' in href or 'compound' in href.lower():
                        compound_name = link.get_text().strip()
                        if compound_name and len(compound_name) > 1:
                            compound_info = {
                                'name': compound_name,
                                'cas': None,
                                'function': None
                            }

                            # Try to extract function (sex pheromone, etc.)
                            for func in ['sex pheromone', 'alarm pheromone', 'aggregation pheromone',
                                        'trail pheromone', 'marking pheromone', 'defensive']:
                                if func in row_text.lower():
                                    compound_info['function'] = func
                                    break

                            compounds.append(compound_info)

        # Also look for compounds in definition lists or other structures
        for text_elem in soup.find_all(['p', 'div', 'span']):
            text = text_elem.get_text()
            # Look for chemical compound patterns
            # Common patterns: systematic names with numbers, acetate, aldehyde, etc.

        if not compounds:
            # Try alternative extraction method
            # Look for any links that might be compounds
            for link in soup.find_all('a', href=True):
                href = link['href']
                text = link.get_text().strip()

                # Chemical compound indicators
                if any(indicator in text.lower() for indicator in
                       ['acetate', 'aldehyde', 'alcohol', 'ol', 'ene', 'yne', 'acid']):
                    if len(text) > 3 and text not in [c['name'] for c in compounds]:
                        compounds.append({
                            'name': text,
                            'cas': None,
                            'function': None
                        })

        return SpeciesData(
            species_name=species_name,
            genus=genus,
            family=family,
            order=order,
            common_name=common_name,
            compounds=compounds
        )

    def scrape_all(self, save_interval: int = 50) -> Dict:
        """
        Scrape all species and their pheromones.

        Args:
            save_interval: Save progress every N species

        Returns:
            Dictionary with all scraped data
        """
        all_data = {
            'species': {},
            'compounds_to_species': {},  # compound_name -> [species_list]
            'metadata': {
                'scrape_date': time.strftime('%Y-%m-%d'),
                'total_species': 0,
                'total_compounds': 0
            }
        }

        # Load existing progress if available
        progress_file = self.data_dir / 'scrape_progress.json'
        if progress_file.exists():
            with open(progress_file) as f:
                all_data = json.load(f)
                self.scraped_species = set(all_data['species'].keys())
                logger.info(f"Resuming from {len(self.scraped_species)} previously scraped species")

        # Get all genus pages
        logger.info("Fetching genus list...")
        genus_urls = self.get_genus_list()

        # For each genus, get species
        species_count = len(self.scraped_species)

        for genus_url in genus_urls:
            genus_name = re.search(r'genus-([^.]+)\.php', genus_url)
            genus_name = genus_name.group(1) if genus_name else "unknown"
            logger.info(f"Processing genus: {genus_name}")

            species_urls = self.get_species_from_genus(genus_url)

            for species_url in species_urls:
                # Skip if already scraped
                if species_url in self.scraped_species:
                    continue

                species_data = self.parse_species_page(species_url)

                if species_data:
                    self.scraped_species.add(species_url)
                    species_count += 1

                    # Store species data
                    all_data['species'][species_data.species_name] = {
                        'genus': species_data.genus,
                        'family': species_data.family,
                        'order': species_data.order,
                        'common_name': species_data.common_name,
                        'compounds': species_data.compounds,
                        'url': species_url
                    }

                    # Build compound -> species mapping
                    for compound in species_data.compounds:
                        comp_name = compound['name']
                        if comp_name not in all_data['compounds_to_species']:
                            all_data['compounds_to_species'][comp_name] = []
                        if species_data.species_name not in all_data['compounds_to_species'][comp_name]:
                            all_data['compounds_to_species'][comp_name].append(species_data.species_name)

                    logger.info(f"Scraped {species_data.species_name}: {len(species_data.compounds)} compounds")

                    # Save progress periodically
                    if species_count % save_interval == 0:
                        all_data['metadata']['total_species'] = len(all_data['species'])
                        all_data['metadata']['total_compounds'] = len(all_data['compounds_to_species'])
                        with open(progress_file, 'w') as f:
                            json.dump(all_data, f, indent=2)
                        logger.info(f"Progress saved: {species_count} species")

        # Final save
        all_data['metadata']['total_species'] = len(all_data['species'])
        all_data['metadata']['total_compounds'] = len(all_data['compounds_to_species'])

        output_file = self.data_dir / 'pherobase_data.json'
        with open(output_file, 'w') as f:
            json.dump(all_data, f, indent=2)

        logger.info(f"Scraping complete! {len(all_data['species'])} species, {len(all_data['compounds_to_species'])} compounds")

        return all_data

    def get_shared_compounds(self, data: Dict = None, min_species: int = 2) -> Dict:
        """
        Find compounds shared by multiple species.

        Args:
            data: Previously scraped data (or load from file)
            min_species: Minimum number of species to consider a compound "shared"

        Returns:
            Dictionary of shared compounds with their species lists
        """
        if data is None:
            data_file = self.data_dir / 'pherobase_data.json'
            if not data_file.exists():
                raise FileNotFoundError("No data file found. Run scrape_all() first.")
            with open(data_file) as f:
                data = json.load(f)

        shared = {}
        for compound, species_list in data['compounds_to_species'].items():
            if len(species_list) >= min_species:
                shared[compound] = species_list

        # Sort by number of species (descending)
        shared = dict(sorted(shared.items(), key=lambda x: len(x[1]), reverse=True))

        return shared


def main():
    """Main entry point for scraping."""
    import argparse

    parser = argparse.ArgumentParser(description='Scrape Pherobase for pheromone-species data')
    parser.add_argument('--delay', type=float, default=1.5, help='Delay between requests (seconds)')
    parser.add_argument('--data-dir', type=str, default='data', help='Directory for output data')
    parser.add_argument('--test', action='store_true', help='Test mode - scrape only first few pages')

    args = parser.parse_args()

    scraper = PherobaseScraper(delay=args.delay, data_dir=args.data_dir)

    if args.test:
        # Test mode - just try one genus
        logger.info("Running in test mode...")
        test_url = f"{BASE_URL}/database/genus/genus-Apis.php"
        species_urls = scraper.get_species_from_genus(test_url)
        logger.info(f"Found {len(species_urls)} species in genus Apis")

        if species_urls:
            data = scraper.parse_species_page(species_urls[0])
            if data:
                logger.info(f"Test scrape of {data.species_name}: {len(data.compounds)} compounds")
                print(json.dumps(asdict(data) if hasattr(data, '__dataclass_fields__') else
                                {'species_name': data.species_name, 'compounds': data.compounds}, indent=2))
    else:
        data = scraper.scrape_all()
        shared = scraper.get_shared_compounds(data)

        print(f"\n{'='*60}")
        print(f"SCRAPING COMPLETE")
        print(f"{'='*60}")
        print(f"Total species: {len(data['species'])}")
        print(f"Total compounds: {len(data['compounds_to_species'])}")
        print(f"Compounds shared by 2+ species: {len(shared)}")
        print(f"\nTop 10 most-shared compounds:")
        for i, (compound, species) in enumerate(list(shared.items())[:10]):
            print(f"  {i+1}. {compound}: {len(species)} species")


if __name__ == '__main__':
    main()
