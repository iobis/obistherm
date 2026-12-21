######################### OBIS sea temperature dataset ########################
# November 2026
# Author: Silas C. Principe
# Contact: s.principe@unesco.org
#
######################## Generate DataCite XML (citation) ######################
# Creates a DataCite metadata file for obistherm that cites all the OBIS
# datasets used in the product (relation type "HasPart"). For each dataset the
# DOI is used when available, otherwise the dataset URL.

library(xml2)
source("functions/used_datasets.R")

settings <- yaml::read_yaml("settings.yml", readLines.warn = FALSE)
input_folder <- settings$outfolder_aggregated
output_file <- "obistherm_datacite.xml"

# DOI of the obistherm product (placeholder, replace when the DOI is minted)
obistherm_doi <- "10.25607/OBIS.OBISTHERM.8ykz5g29"

# Datasets used (DOI when available, otherwise URL) ------
related <- get_used_datasets(input_folder)

# Build XML ------
ns <- "http://datacite.org/schema/kernel-4"
xsi <- "http://www.w3.org/2001/XMLSchema-instance"

doc <- xml_new_root("resource", xmlns = ns)
xml_set_attr(doc, "xmlns:xsi", xsi)
xml_set_attr(doc, "xsi:schemaLocation",
             paste(ns, "http://schema.datacite.org/meta/kernel-4/metadata.xsd"))

xml_add_child(doc, "identifier", obistherm_doi, identifierType = "DOI")

creators <- xml_add_child(doc, "creators")
ioc_name <- "Intergovernmental Oceanographic Commission of UNESCO"
ioc_ror <- "https://ror.org/01qk7v094"

creator <- xml_add_child(creators, "creator")
xml_add_child(creator, "creatorName", "Ocean Biodiversity Information System (OBIS)",
              nameType = "Organizational")
xml_add_child(creator, "affiliation", ioc_name,
              affiliationIdentifier = ioc_ror,
              affiliationIdentifierScheme = "ROR",
              schemeURI = "https://ror.org")
creator <- xml_add_child(creators, "creator")
xml_add_child(creator, "creatorName", ioc_name, nameType = "Organizational")
xml_add_child(creator, "nameIdentifier", ioc_ror,
              nameIdentifierScheme = "ROR", schemeURI = "https://ror.org")

titles <- xml_add_child(doc, "titles")
xml_add_child(titles, "title", paste0(
    "obistherm - OBIS occurrence data matched with monthly sea temperature - ",
    Sys.Date(), "."
))

xml_add_child(doc, "publisher", "Ocean Biodiversity Information System (OBIS)")
xml_add_child(doc, "publicationYear", format(Sys.Date(), "%Y"))
xml_add_child(doc, "resourceType", resourceTypeGeneral = "Dataset")

rel <- xml_add_child(doc, "relatedIdentifiers")
for (i in seq_len(nrow(related))) {
    xml_add_child(rel, "relatedIdentifier", related$identifier[i],
                  relatedIdentifierType = related$type[i],
                  relationType = "HasPart")
}

xml_add_child(doc, "version", as.character(Sys.Date()))

write_xml(doc, output_file)
cat("DataCite XML written to", output_file, "\n")
