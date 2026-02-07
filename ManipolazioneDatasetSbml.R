# Manipolazione dataset


library(xml2)
library(tidyverse)

setwd("/Users/anna/Desktop/ADS/ADSproject")

pathways <-  read_delim("ReactomePathways.txt", col_names = c("files", "reaction_name", "species"))

pathways <- pathways %>%
  filter(species=="Homo sapiens") %>%
  select(-species)

doc <- read_xml("/Users/anna/Desktop/ADS/progetto/selected/R-HSA-8978868.sbml")
ns <- xml_ns_rename(xml_ns(doc), d1 = "sbml") 
pathway_name <- xml_attr(xml_find_first(doc, ".//sbml:model", ns), "name")

species_nodes <- xml_find_all(doc, ".//sbml:species", ns) %>%
  map_df(~{
    id <- xml_attr(.x, "id")
    name <- xml_attr(.x, "name")
    
    # recupera annotazioni ChEBI/Reactome se name è vuoto
    rdf <- xml_find_first(.x, ".//rdf:RDF", ns)
    chebi <- xml_find_first(rdf, ".//bqbiol:hasPart/rdf:li", ns)
    chebi_id <- if(!is.na(chebi)) xml_attr(chebi, "resource") else NA_character_
    
    # estrai parte tra [] come compartimento e rimuovila da label
    compartment_from_name <- str_extract(name, "\\[.*\\]") %>%
      str_remove_all("\\[|\\]")  # togli le parentesi
    label_clean <- str_remove(name, "\\s*\\[.*\\]$")  # rimuovi parte tra []
    
    tibble(
      id = id,
      name = name,
      label = ifelse(!is.na(name) & name != "", label_clean, chebi_id),
      compartment = ifelse(!is.na(compartment_from_name), compartment_from_name,
                           xml_attr(.x, "compartment")), # fallback se non c'è []
      type = xml_attr(.x, "sboTerm"),
    )
  })

reactions <- xml_find_all(doc, ".//sbml:reaction", ns) %>%
  map_df(~{
    rxn_id <- xml_attr(.x, "id")
    rxn_name <- xml_attr(.x, "name")
    reaction_label <- ifelse(!is.na(rxn_name) & rxn_name != "", rxn_name, rxn_id)
    
    # reagenti (reactants)
    reactants <- xml_find_all(.x, ".//sbml:listOfReactants/sbml:speciesReference", ns) %>%
      xml_attr("species")
    
    # prodotti (products)
    products <- xml_find_all(.x, ".//sbml:listOfProducts/sbml:speciesReference", ns) %>%
      xml_attr("species")
    
    # combinazione reactant -> product
    if(length(reactants) > 0 & length(products) > 0) {
      expand.grid(from = reactants, to = products, stringsAsFactors = FALSE) %>%
        mutate(
          reaction_id = rxn_id,
          reaction_label = reaction_label
        )
    } else {
      tibble(from = character(0), to = character(0),
             reaction_id = character(0), reaction_label = character(0),
             pathway_name = character(0), pathway_file = character(0))
    }
  })

species_nodes
reactions

write_csv(species_nodes, "nodes.csv")
write_csv(reactions, "edges.csv")


