import requests
import json
import time

key = '918f2602787082fd0162a427054d04a24007'
api_endpoint = "https://api.ncbi.nlm.nih.gov/datasets/v2"

# Make a request of the NCBI REST v2 API
# The method enforces that at least 100ms pass in the course of execution, as a crude mechanism to ensure ratelimits are not exceeded.
def NCBI(url):
	global api_endpoint
	global key
	
	start = time.time()
	
	r = requests.get(api_endpoint + url, headers={"api-key": key, "Accept": "application/json"})
	
	if r.status_code != 200:
		raise Exception(f"The NCBI API returned code {r.status_code} with body: \n{json.dumps(r.json(), indent=2)}")
	
	while time.time() - start < 0.1:
		continue
	
	return r.json()

class Taxon:
	def __init__(self, r, parent):
		if "taxonomy" not in r:
			raise Exception("Report is not a taxon.")
		
		taxon = r["taxonomy"]
		
		if "tax_id" not in taxon:
			raise Exception("Taxon lacks a tax_id")
		
		self.tax_id = taxon["tax_id"]
		self.current_scientific_name = ""
		self.common_names = []
		self.rank = None
		
		# Get rank
		if "rank" in taxon:
			self.rank = taxon["rank"]
		
		# Get name(s)
		if "curator_common_name" in taxon:
			self.common_names.append(taxon["curator_common_name"])
		
		if "other_common_names" in taxon:
			self.common_names += taxon["other_common_names"]
		
		if "current_scientific_name" in taxon:
			self.current_scientific_name = taxon["current_scientific_name"]["name"]
		
		# Record parent taxa
		self.parent = parent
		self.children = None
	
	# Disconnect from the tree and allow this taxon to be garbage-collected.
	def prune(self):
		self.parent.children.remove(self)
		self.parent = None
	
	# Checks if this taxon has a chance of having relevant descendant taxa.
	# If not, prune it and return true. Otherwise, do nothing and return false.
	# If its children have been enumerated, recursively calls itself on children.
	def consider_pruning(self, indent=0):
		indent_str = " "*indent
		#print(f"{indent_str}Considering pruning '{self.get_header_string()}'...")
		
		if self.current_scientific_name == "environmental samples" or self.current_scientific_name.startswith("unclassified "):
			#print(f"{indent_str}Pruning (name)")
			self.prune()
			return True
		
		# Check if children have been enumerated.
		if self.children is not None:
			orig_children = [] # Clone self.children to avoid iterating over the array while it is being modified by recursive calls.
			for child in self.children:
				orig_children.append(child)
				
			for child in orig_children:
				child.consider_pruning(indent+2)
			
			if len(self.children) > 0 or len(self.common_names) > 0:
				#print(f"{indent_str}Not Pruning (have children or common name)")
				return False
			
			else:
				# All children have been pruned or we had none to begin with, and we do not have a common name.
				# Therefore, this node can be pruned.
				#print(f"{indent_str}Pruning (no children or common name)")
				self.prune()
				return True
		
		# Our children have not been enumerated.
		else:
			#print(f"{indent_str}Not Pruning (children not yet enumerated)")
			return False
	
	# Finds all leaf nodes with children == None (children not yet enumerated) and sets their children to []
	# This alters the behavior of consider_pruning(), making it remove branches which have no common name even if they could have a branch with a common name, given further iterations.
	def clip_leaves(self):
		if self.children is None:
			self.children = []
		else:
			for child in self.children:
				child.clip_leaves()
	
	def get_header_string(self):
		return f"{self.tax_id}: {self.current_scientific_name} ({", ".join(self.common_names)})"
	
	def get_tree_string(self, indent=0):
		ret = f"{' '*indent}{self.get_header_string()}"
		
		if self.children is not None:
			for child in self.children:
				ret += "\n" + child.get_tree_string(indent+2)
		
		return ret
	
	def __repr__(self):
		return self.get_tree_string(0)
	
	def __str__(self):
		return self.get_tree_string(0)
		

# This is a critical function expecting an array of two-tuples.
# The former value of each tuple is a Taxon and the latter value is an array of taxids of its children.
# This function builds out all the taxids and attaches them to their parents as specified by the passed relations.
# Returns an array of all the taxa built.
def build_children_of_taxa(relations):
	if len(relations) == 0:
		return []
	
	taxids = []
	for relation in relations:
		taxids += relation[1]
	
	taxids_str = str(taxids[0])
	for taxid_i in range(1, len(taxids)):
		taxids_str += f",{taxids[taxid_i]}"
	
	name_reports = NCBI(f"/taxonomy/taxon/{taxids_str}/name_report")
	
	# Build a map of taxids onto name reports for that taxon.
	name_reports_map = {}
	for report in name_reports["reports"]:
		report_id = int(report["taxonomy"]["tax_id"])
		name_reports_map[report_id] = report
	
	# Construct the children of the taxa.
	built_taxa = []
	for relation in relations:
		taxon = relation[0]
		
		taxon.children = []
		for child_taxid in relation[1]:
			child_taxon = Taxon(name_reports_map[child_taxid], taxon)
			built_taxa.append(child_taxon)
			taxon.children.append(child_taxon)
	
	return built_taxa

# Maximum nodes we will request per NCBI API call.
# Can be exceeded if a taxon has more children than this...
max_nodes_per_req = 100

max_rounds = 1000

metazoa = Taxon(NCBI("/taxonomy/taxon/33208/name_report")["reports"][0], None)
taxa_queue = [metazoa]

round_num = 1
while len(taxa_queue) > 0:
	if round_num > max_rounds:
		break
	
	print(f"Round {round_num}; {len(taxa_queue)} taxa enqueued.")
	round_num += 1
	
	# Obtain up to max_nodes_per_req taxa to get the children of.
	# This step also prunes unpromosing nodes...
	taxa_this_round = []
	while len(taxa_this_round) < max_nodes_per_req and len(taxa_queue) > 0:
		if taxa_queue[0].children is not None:
			raise Exception(f"Enqueued taxa '{taxa_queue[0].current_scientific_name}' ({taxa_queue[0].tax_id}) has already been processed.")
		
		if not taxa_queue[0].consider_pruning():
			taxa_this_round.append(taxa_queue[0])
		
		del taxa_queue[0]
	
	# Construct a comma-seperated list of the taxa whose children we are enumerating.
	taxa_str = str(taxa_this_round[0].tax_id)
	for i in range(1, len(taxa_this_round)):
		taxa_str += f",{taxa_this_round[i].tax_id}"
	
	# Obtains lists of children taxids for all the given nodes
	children_report = NCBI(f"/taxonomy/taxon/{taxa_str}/filtered_subtree")["edges"]
	
	# Build a queue of nodes to get the names of, intermittently calling the API to flush them to the tree.
	taxa_to_build = [] # Two-tuples associating taxons with arrays of their childrens' taxids.
	num_taxa_to_build = 0
	num_builds = 0
	for taxon_i in range(len(taxa_this_round)):
		taxon = taxa_this_round[taxon_i]
		taxon_children_report = children_report[str(taxon.tax_id)]
		
		if "visible_children" in taxon_children_report:
			taxon_children_relation = (taxon, taxon_children_report["visible_children"])
			num_taxon_children = len(taxon_children_relation[1])
			
			if num_taxa_to_build > 0 and num_taxa_to_build + num_taxon_children > max_nodes_per_req:
				# Building the current taxa in addition all enqueued taxa would require exceeding max_nodes_per_req.
				# Therefore, build out all the enqueued taxa and wipe the existing queue.
				# Built children are enqueued.
				num_builds += 1
				print(f"  Build {num_builds}; Building {num_taxa_to_build} taxa.")
				
				taxa_queue += build_children_of_taxa(taxa_to_build)
				taxa_to_build = []
				num_taxa_to_build = 0
			
			# Enqueue the current taxa to have its children built.
			taxa_to_build.append(taxon_children_relation)
			num_taxa_to_build += num_taxon_children
		
		# Build out existing queue before breaking out of the loop.
		# Built children are enqueued.
		if taxon_i + 1 == len(taxa_this_round) and num_taxa_to_build > 0:
			num_builds += 1
			print(f"  Build {num_builds} (final); Building {num_taxa_to_build} taxa.")
			
			taxa_queue += build_children_of_taxa(taxa_to_build)

print("==== Taxa Completed ====")

metazoa.clip_leaves()
metazoa.consider_pruning()
print(metazoa)