# Shared constants for the full startup: synapse/NT thresholds, NT name vectors, class orders,
# chosen hemilineages (data/reference/ito_lee_hemilineage_choices.csv) and the DCV percentile brackets.
strong.weight = 10
strong.norm = 0.01
flywire.synapse.threshold = 10
flywire.weak.synapse.threshold = 5
flywire.synapse.strong.threshold = 25
hemibrain.synapse.threshold = 10
flywire.cleft.threshold = 50
nt.thresh = 0.3
hemibrain.synapse.confidence.threshold  = 0.5
pre.n.thresh = 100
conf.nt.p.thresh = 0.10
nt.confidence.thresh = 0.5 # upper 50% best confidence NTs
norm.thresh = 0.2
k = 30

# NT name groups
possible.nts = c("acetylcholine", "gaba", "glutamate", "dopamine", "serotonin", "octopamine", "unknown")
classic.nts = c("acetylcholine", "gaba", "glutamate")
inhib = c("gaba", "glutamate")
excit = c("acetylcholine")
modulatory = c("dopamine", "octopamine","serotonin")
axon.dendrite = c("axon", "dendrite", "2", "3")
good.nts = c("acetylcholine", "glutamate", "gaba", "dopamine", "serotonin", "octopamine")
comp_connections = c("axon-dendrite", "dendrite-dendrite", "axon-axon", "dendrite-axon")
nt.cols = c("gaba", "acetylcholine", "glutamate", "octopamine", "serotonin", "dopamine", "neither")
poss.label.nts <- c("dendrite_acetylcholine",  "axon_acetylcholine", "dendrite_glutamate", "axon_glutamate", "dendrite_gaba",  "axon_gaba")

# NT groups
nt.comparisons <- list(c("acetylcholine", "glutamate"),
                       c("glutamate", "gaba"),
                       c("acetylcholine", "dopamine"),
                       c("acetylcholine", "serotonin"),
                       c("acetylcholine", "octopamine"))
poss.nts <- c("acetylcholine","glutamate", "gaba", "dopamine", "serotonin", "octopamine", "neither", "unknown")
classic.nts <- c("acetylcholine","glutamate", "gaba")
poss.nts.plot <- c("acetylcholine","glutamate", "gaba", "dopamine", "serotonin", "octopamine")
plot.nts <- c("acetylcholine", "glutamate", "gaba", "dopamine", "serotonin",
              "octopamine", "neither", "unknown", "uncertain", "missing")
fast.nts <- c(possible.nts, 'nitric oxide', 'histamine', 'tyramine', 'glycine')

# Olfactory class order
class.order = c("ORN", "THRN", "ALLN", "uPN", "mPN", "WEDPN", "LHON",
                "LHLN", "TOON", "MBON", "DAN", "LHCENT", "DN")

# Hemilineages chosen for analysis (exported from SeaTable); primary hemilineages dropped
hl.ft <- readr::read_csv(file = "data/reference/ito_lee_hemilineage_choices.csv")
chosen.hemilineages <- sort(hl.ft$ito_lee_hemilineage)
chosen.hemilineages <- chosen.hemilineages[!grepl('prim|Prim', chosen.hemilineages)]

# percentile brackets
brackets <- c("<1st", "1st", "5th", "25th", "50th", "75th", "95th", "99th")
