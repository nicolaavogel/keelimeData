# install Entrez Direct if needed
#sh -c "$(curl -fsSL https://ftp.ncbi.nlm.nih.gov/entrez/entrezdirect/install-edirect.sh)"

accessions=(
OZ260445.1 OZ260446.1 OZ260447.1 OZ260448.1
OZ260449.1 OZ260450.1 OZ260451.1 OZ260452.1
OZ260453.1 OZ260454.1 OZ260455.1 OZ260456.1
OZ260457.1 OZ260458.1
)

for acc in "${accessions[@]}"; do
  echo "Downloading $acc ..."
  efetch -db nucleotide -format fasta -id "$acc" > "${acc}.fasta"
done

