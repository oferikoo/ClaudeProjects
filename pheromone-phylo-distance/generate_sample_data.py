"""
Generate sample data and create visualizations for demonstration.
"""

import json
import numpy as np
import random
from pathlib import Path

# Sample pheromone compounds with realistic sharing patterns
SAMPLE_COMPOUNDS = [
    # Highly shared compounds (common moth pheromones)
    ("(Z)-11-hexadecenal", ["Heliothis virescens", "Heliothis armigera", "Helicoverpa zea",
                            "Spodoptera frugiperda", "Spodoptera exigua", "Agrotis ipsilon",
                            "Trichoplusia ni", "Autographa californica", "Mamestra brassicae",
                            "Mythimna unipuncta", "Pseudaletia separata", "Sesamia inferens"]),
    ("(Z)-9-tetradecenyl acetate", ["Choristoneura fumiferana", "Choristoneura rosaceana",
                                     "Archips argyrospila", "Argyrotaenia velutinana",
                                     "Pandemis limitata", "Platynota stultana"]),
    ("(E,E)-8,10-dodecadien-1-ol", ["Cydia pomonella", "Cydia molesta", "Grapholita funebrana",
                                     "Grapholita molesta", "Lobesia botrana"]),
    ("(Z)-7-dodecenyl acetate", ["Pectinophora gossypiella", "Platyedra subcinerea",
                                  "Sitotroga cerealella", "Ephestia kuehniella"]),
    ("(E)-11-tetradecenyl acetate", ["Agrotis segetum", "Agrotis exclamationis",
                                      "Scotia ipsilon", "Euxoa auxiliaris"]),
    # Cross-family compounds
    ("(Z)-11-hexadecenyl acetate", ["Heliothis virescens", "Plutella xylostella",
                                     "Tuta absoluta", "Phthorimaea operculella",
                                     "Keiferia lycopersicella"]),
    ("methyl (E,E,Z)-2,4,6-decatrienoate", ["Apis mellifera", "Apis cerana", "Apis dorsata",
                                             "Apis florea"]),  # Bee pheromone
    ("(Z)-9-tricosene", ["Musca domestica", "Musca autumnalis", "Stomoxys calcitrans"]),  # Fly
    # Cross-order examples (alarm pheromones, etc.)
    ("(E)-beta-farnesene", ["Myzus persicae", "Acyrthosiphon pisum", "Aphis gossypii",
                            "Rhopalosiphum maidis", "Brevicoryne brassicae",
                            "Sitobion avenae", "Schizaphis graminum"]),  # Aphid alarm
    ("hexanal", ["Apis mellifera", "Bombus terrestris", "Vespula germanica",
                 "Solenopsis invicta", "Camponotus pennsylvanicus"]),  # Alarm across Hymenoptera
    ("2-heptanone", ["Apis mellifera", "Bombus impatiens", "Megachile rotundata",
                     "Osmia bicornis"]),
    ("geraniol", ["Apis mellifera", "Apis cerana", "Bombus terrestris", "Bombus pascuorum"]),
    # More moth pheromones
    ("(Z)-11-tetradecenal", ["Spodoptera litura", "Spodoptera littoralis", "Spodoptera eridania"]),
    ("(E,Z)-7,9-dodecadienyl acetate", ["Lobesia botrana", "Eupoecilia ambiguella"]),
    ("(Z,Z)-11,13-hexadecadienal", ["Helicoverpa armigera", "Helicoverpa punctigera"]),
    # Beetle pheromones
    ("(+)-alpha-pinene", ["Dendroctonus ponderosae", "Dendroctonus frontalis",
                          "Ips typographus", "Ips pini"]),
    ("frontalin", ["Dendroctonus frontalis", "Dendroctonus brevicomis", "Dendroctonus ponderosae"]),
    ("sulcatol", ["Gnathotrichus sulcatus", "Gnathotrichus retusus"]),
    # Additional compounds for distribution
    ("(Z)-8-dodecenyl acetate", ["Grapholita molesta", "Cydia pomonella"]),
    ("(E)-8-dodecenyl acetate", ["Grapholita molesta"]),  # Single species - won't be in shared
]

# Taxonomic information for sample species
SPECIES_TAXONOMY = {
    # Moths - Noctuidae
    "Heliothis virescens": {"family": "Noctuidae", "order": "Lepidoptera", "genus": "Heliothis"},
    "Heliothis armigera": {"family": "Noctuidae", "order": "Lepidoptera", "genus": "Heliothis"},
    "Helicoverpa zea": {"family": "Noctuidae", "order": "Lepidoptera", "genus": "Helicoverpa"},
    "Helicoverpa armigera": {"family": "Noctuidae", "order": "Lepidoptera", "genus": "Helicoverpa"},
    "Helicoverpa punctigera": {"family": "Noctuidae", "order": "Lepidoptera", "genus": "Helicoverpa"},
    "Spodoptera frugiperda": {"family": "Noctuidae", "order": "Lepidoptera", "genus": "Spodoptera"},
    "Spodoptera exigua": {"family": "Noctuidae", "order": "Lepidoptera", "genus": "Spodoptera"},
    "Spodoptera litura": {"family": "Noctuidae", "order": "Lepidoptera", "genus": "Spodoptera"},
    "Spodoptera littoralis": {"family": "Noctuidae", "order": "Lepidoptera", "genus": "Spodoptera"},
    "Spodoptera eridania": {"family": "Noctuidae", "order": "Lepidoptera", "genus": "Spodoptera"},
    "Agrotis ipsilon": {"family": "Noctuidae", "order": "Lepidoptera", "genus": "Agrotis"},
    "Agrotis segetum": {"family": "Noctuidae", "order": "Lepidoptera", "genus": "Agrotis"},
    "Agrotis exclamationis": {"family": "Noctuidae", "order": "Lepidoptera", "genus": "Agrotis"},
    "Trichoplusia ni": {"family": "Noctuidae", "order": "Lepidoptera", "genus": "Trichoplusia"},
    "Autographa californica": {"family": "Noctuidae", "order": "Lepidoptera", "genus": "Autographa"},
    "Mamestra brassicae": {"family": "Noctuidae", "order": "Lepidoptera", "genus": "Mamestra"},
    "Mythimna unipuncta": {"family": "Noctuidae", "order": "Lepidoptera", "genus": "Mythimna"},
    "Pseudaletia separata": {"family": "Noctuidae", "order": "Lepidoptera", "genus": "Pseudaletia"},
    "Sesamia inferens": {"family": "Noctuidae", "order": "Lepidoptera", "genus": "Sesamia"},
    "Scotia ipsilon": {"family": "Noctuidae", "order": "Lepidoptera", "genus": "Scotia"},
    "Euxoa auxiliaris": {"family": "Noctuidae", "order": "Lepidoptera", "genus": "Euxoa"},
    # Moths - Tortricidae
    "Choristoneura fumiferana": {"family": "Tortricidae", "order": "Lepidoptera", "genus": "Choristoneura"},
    "Choristoneura rosaceana": {"family": "Tortricidae", "order": "Lepidoptera", "genus": "Choristoneura"},
    "Archips argyrospila": {"family": "Tortricidae", "order": "Lepidoptera", "genus": "Archips"},
    "Argyrotaenia velutinana": {"family": "Tortricidae", "order": "Lepidoptera", "genus": "Argyrotaenia"},
    "Pandemis limitata": {"family": "Tortricidae", "order": "Lepidoptera", "genus": "Pandemis"},
    "Platynota stultana": {"family": "Tortricidae", "order": "Lepidoptera", "genus": "Platynota"},
    "Cydia pomonella": {"family": "Tortricidae", "order": "Lepidoptera", "genus": "Cydia"},
    "Cydia molesta": {"family": "Tortricidae", "order": "Lepidoptera", "genus": "Cydia"},
    "Grapholita funebrana": {"family": "Tortricidae", "order": "Lepidoptera", "genus": "Grapholita"},
    "Grapholita molesta": {"family": "Tortricidae", "order": "Lepidoptera", "genus": "Grapholita"},
    "Lobesia botrana": {"family": "Tortricidae", "order": "Lepidoptera", "genus": "Lobesia"},
    "Eupoecilia ambiguella": {"family": "Tortricidae", "order": "Lepidoptera", "genus": "Eupoecilia"},
    # Moths - Gelechiidae
    "Pectinophora gossypiella": {"family": "Gelechiidae", "order": "Lepidoptera", "genus": "Pectinophora"},
    "Platyedra subcinerea": {"family": "Gelechiidae", "order": "Lepidoptera", "genus": "Platyedra"},
    "Sitotroga cerealella": {"family": "Gelechiidae", "order": "Lepidoptera", "genus": "Sitotroga"},
    "Tuta absoluta": {"family": "Gelechiidae", "order": "Lepidoptera", "genus": "Tuta"},
    "Phthorimaea operculella": {"family": "Gelechiidae", "order": "Lepidoptera", "genus": "Phthorimaea"},
    "Keiferia lycopersicella": {"family": "Gelechiidae", "order": "Lepidoptera", "genus": "Keiferia"},
    # Moths - Pyralidae
    "Ephestia kuehniella": {"family": "Pyralidae", "order": "Lepidoptera", "genus": "Ephestia"},
    # Moths - Plutellidae
    "Plutella xylostella": {"family": "Plutellidae", "order": "Lepidoptera", "genus": "Plutella"},
    # Bees - Apidae
    "Apis mellifera": {"family": "Apidae", "order": "Hymenoptera", "genus": "Apis"},
    "Apis cerana": {"family": "Apidae", "order": "Hymenoptera", "genus": "Apis"},
    "Apis dorsata": {"family": "Apidae", "order": "Hymenoptera", "genus": "Apis"},
    "Apis florea": {"family": "Apidae", "order": "Hymenoptera", "genus": "Apis"},
    "Bombus terrestris": {"family": "Apidae", "order": "Hymenoptera", "genus": "Bombus"},
    "Bombus impatiens": {"family": "Apidae", "order": "Hymenoptera", "genus": "Bombus"},
    "Bombus pascuorum": {"family": "Apidae", "order": "Hymenoptera", "genus": "Bombus"},
    # Bees - Megachilidae
    "Megachile rotundata": {"family": "Megachilidae", "order": "Hymenoptera", "genus": "Megachile"},
    "Osmia bicornis": {"family": "Megachilidae", "order": "Hymenoptera", "genus": "Osmia"},
    # Wasps/Ants
    "Vespula germanica": {"family": "Vespidae", "order": "Hymenoptera", "genus": "Vespula"},
    "Solenopsis invicta": {"family": "Formicidae", "order": "Hymenoptera", "genus": "Solenopsis"},
    "Camponotus pennsylvanicus": {"family": "Formicidae", "order": "Hymenoptera", "genus": "Camponotus"},
    # Flies - Muscidae
    "Musca domestica": {"family": "Muscidae", "order": "Diptera", "genus": "Musca"},
    "Musca autumnalis": {"family": "Muscidae", "order": "Diptera", "genus": "Musca"},
    "Stomoxys calcitrans": {"family": "Muscidae", "order": "Diptera", "genus": "Stomoxys"},
    # Aphids - Aphididae
    "Myzus persicae": {"family": "Aphididae", "order": "Hemiptera", "genus": "Myzus"},
    "Acyrthosiphon pisum": {"family": "Aphididae", "order": "Hemiptera", "genus": "Acyrthosiphon"},
    "Aphis gossypii": {"family": "Aphididae", "order": "Hemiptera", "genus": "Aphis"},
    "Rhopalosiphum maidis": {"family": "Aphididae", "order": "Hemiptera", "genus": "Rhopalosiphum"},
    "Brevicoryne brassicae": {"family": "Aphididae", "order": "Hemiptera", "genus": "Brevicoryne"},
    "Sitobion avenae": {"family": "Aphididae", "order": "Hemiptera", "genus": "Sitobion"},
    "Schizaphis graminum": {"family": "Aphididae", "order": "Hemiptera", "genus": "Schizaphis"},
    # Beetles - Curculionidae (bark beetles)
    "Dendroctonus ponderosae": {"family": "Curculionidae", "order": "Coleoptera", "genus": "Dendroctonus"},
    "Dendroctonus frontalis": {"family": "Curculionidae", "order": "Coleoptera", "genus": "Dendroctonus"},
    "Dendroctonus brevicomis": {"family": "Curculionidae", "order": "Coleoptera", "genus": "Dendroctonus"},
    "Ips typographus": {"family": "Curculionidae", "order": "Coleoptera", "genus": "Ips"},
    "Ips pini": {"family": "Curculionidae", "order": "Coleoptera", "genus": "Ips"},
    "Gnathotrichus sulcatus": {"family": "Curculionidae", "order": "Coleoptera", "genus": "Gnathotrichus"},
    "Gnathotrichus retusus": {"family": "Curculionidae", "order": "Coleoptera", "genus": "Gnathotrichus"},
}

# Approximate divergence times (Ma) for taxonomic levels
DIVERGENCE_TIMES = {
    ("same", "species"): (0, 2),
    ("same", "genus"): (2, 15),
    ("same", "family"): (15, 60),
    ("same", "order"): (60, 150),
    ("Lepidoptera", "Hymenoptera"): (280, 320),
    ("Lepidoptera", "Diptera"): (260, 300),
    ("Lepidoptera", "Coleoptera"): (280, 320),
    ("Lepidoptera", "Hemiptera"): (300, 350),
    ("Hymenoptera", "Diptera"): (250, 290),
    ("Hymenoptera", "Coleoptera"): (280, 320),
    ("Hymenoptera", "Hemiptera"): (300, 350),
    ("Diptera", "Coleoptera"): (280, 320),
    ("Diptera", "Hemiptera"): (300, 350),
    ("Coleoptera", "Hemiptera"): (300, 350),
}


def get_lca_rank(sp1_tax, sp2_tax):
    """Determine lowest common ancestor rank."""
    if sp1_tax["genus"] == sp2_tax["genus"]:
        return "genus"
    elif sp1_tax["family"] == sp2_tax["family"]:
        return "family"
    elif sp1_tax["order"] == sp2_tax["order"]:
        return "order"
    else:
        return "class"  # Insecta


def get_divergence_time(sp1_tax, sp2_tax):
    """Estimate divergence time based on taxonomy."""
    lca = get_lca_rank(sp1_tax, sp2_tax)

    if lca == "genus":
        return random.uniform(2, 15)
    elif lca == "family":
        return random.uniform(15, 60)
    elif lca == "order":
        return random.uniform(60, 150)
    else:
        # Different orders
        ord1, ord2 = sp1_tax["order"], sp2_tax["order"]
        key = tuple(sorted([ord1, ord2]))
        if key in DIVERGENCE_TIMES:
            low, high = DIVERGENCE_TIMES[key]
            return random.uniform(low, high)
        else:
            return random.uniform(280, 350)


def generate_sample_data():
    """Generate sample analysis results."""
    results = []

    for compound, species_list in SAMPLE_COMPOUNDS:
        if len(species_list) < 2:
            continue

        pairs = []
        lca_distribution = {}

        for i, sp1 in enumerate(species_list):
            for sp2 in species_list[i+1:]:
                if sp1 not in SPECIES_TAXONOMY or sp2 not in SPECIES_TAXONOMY:
                    continue

                tax1 = SPECIES_TAXONOMY[sp1]
                tax2 = SPECIES_TAXONOMY[sp2]

                lca_rank = get_lca_rank(tax1, tax2)
                div_time = get_divergence_time(tax1, tax2)

                pairs.append({
                    "species1": sp1,
                    "species2": sp2,
                    "lca_rank": lca_rank,
                    "divergence_time_mya": div_time,
                    "taxonomic_distance": {"genus": 2, "family": 4, "order": 6, "class": 8}.get(lca_rank, 10)
                })

                lca_distribution[lca_rank] = lca_distribution.get(lca_rank, 0) + 1

        if pairs:
            div_times = [p["divergence_time_mya"] for p in pairs]
            tax_dists = [p["taxonomic_distance"] for p in pairs]

            results.append({
                "compound": compound,
                "species_count": len(species_list),
                "species_list": species_list,
                "pair_count": len(pairs),
                "pairs": pairs,
                "max_divergence_time_mya": max(div_times),
                "mean_divergence_time_mya": sum(div_times) / len(div_times),
                "max_taxonomic_distance": max(tax_dists),
                "mean_taxonomic_distance": sum(tax_dists) / len(tax_dists),
                "lca_distribution": lca_distribution
            })

    return results


def main():
    # Generate sample data
    data_dir = Path("data")
    data_dir.mkdir(exist_ok=True)

    results = generate_sample_data()

    with open(data_dir / "analysis_results.json", "w") as f:
        json.dump(results, f, indent=2)

    print(f"Generated sample data for {len(results)} compounds")
    print(f"Saved to data/analysis_results.json")


if __name__ == "__main__":
    main()
