#!/usr/bin/env python3
"""Generate PLASTID-only BEAST XMLs, identical in every setting to the nuclear-only run
(scripts/150_generate_rad_beast_orc_nuclear.py): ORC relaxed clock, HKY+G4+I, same
calibrations, priors, starting tree, 100M states, logEvery 10,000. Only the alignment differs:
the eight plastid (NC_017609.1) loci are KEPT and all nuclear loci dropped.
Purpose: compare plastid vs nuclear topology with an identical method.
Original 150 docstring follows.

Source: 16_rad_beast/xml/rad29_peq_{scenario}_combined_rateprior_unconstrained_template.xml
Changes relative to the source (everything else, incl. both node calibrations,
the clock-rate prior, ucld-stdev prior, Yule prior and starting tree, is kept):
  1. drop the eight plastid (NC_017609.1) loci from every sequence;
  2. replace the discrete-category UCLN clock by the Optimised Relaxed Clock
     (ORC; Douglas et al. 2021) with real-valued branch rates, its adaptive
     operators, and a Bactrian up-down operator on clockRate (up) / tree (down);
  3. add an estimated proportion of invariant sites (HKY+G4+I);
  4. chainLength 100M, logEvery 10,000.
"""
from pathlib import Path
import csv
import re

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "16_rad_beast/xml"
OUT = ROOT / "26_rad_beast_orc_plastid/xml"
OUT.mkdir(parents=True, exist_ok=True)
PLASTID = "NC_017609.1"

rows = list(csv.DictReader(open(ROOT / "16_rad_beast/inputs/locus_partitions.tsv"), delimiter="\t"))
keep = [(int(r["alignment_start"]) - 1, int(r["alignment_end"])) for r in rows if r["chrom"] == PLASTID]
n_plastid = sum(r["chrom"] == PLASTID for r in rows)
assert n_plastid == 8, n_plastid
nuc_len = sum(e - s for s, e in keep)
total_len = int(rows[-1]["alignment_end"])


def slice_seq(m):
    seq = m.group(2)
    assert len(seq) == total_len, (len(seq), total_len)
    return m.group(1) + "".join(seq[s:e] for s, e in keep) + m.group(3)


ORC_CLOCK = (
    '<input id="branchRates" spec="UCRelaxedClockModel" tree="@tree" rates="@ORCRates" normalize="false">'
    '<distr id="ORCLogNormal" spec="LogNormalDistributionModel" meanInRealSpace="true" S="@ucldStdev">'
    '<parameter name="M" value="1" estimate="false"/></distr>'
    '<parameter id="clockRate" name="clock.rate" value="0.00404145188433" lower="0"/></input>'
)
K = 'spec="beast.base.inference.operator.kernel.KernelDistribution$Bactrian" m="0.95" mode="bactrian_normal"'
ORC_OPERATORS = f"""
 <operator id="clockScaler" spec="ScaleOperator" parameter="@clockRate" scaleFactor="0.5" weight="3"/>
 <operator id="ORCUpDown" spec="beast.base.inference.operator.kernel.BactrianUpDownOperator" scaleFactor="0.75" weight="3"><up idref="clockRate"/><down idref="tree"/></operator>
 <operator id="ORCsigmaSampler" spec="beast.base.evolution.operator.AdaptableOperatorSampler" weight="3">
  <parameter idref="ucldStdev"/>
  <operator id="ORCucldStdevScaler" spec="orc.consoperators.UcldScalerOperator" distr="@ORCLogNormal" rates="@ORCRates" scaleFactor="0.5" stdev="@ucldStdev" weight="1"><kernel {K}/></operator>
  <operator id="ORCUcldStdevRandomWalk" spec="beast.base.inference.operator.kernel.BactrianRandomWalkOperator" parameter="@ucldStdev" scaleFactor="0.1" weight="1"><kernelDistribution {K}/></operator>
  <operator id="ORCUcldStdevScale" spec="beast.base.evolution.operator.kernel.BactrianScaleOperator" parameter="@ucldStdev" scaleFactor="0.5" weight="1"><kernelDistribution {K}/></operator>
  <operator id="ORCSampleFromPrior_sigma" spec="orc.operators.SampleFromPriorOperator" parameter="@ucldStdev" prior2="@ucldPrior" weight="1"/>
 </operator>
 <operator id="ORCRatesRoot" spec="beast.base.evolution.operator.AdaptableOperatorSampler" parameter="@ORCRates" tree="@tree" weight="1">
  <operator id="ORCRootOperator1" spec="orc.consoperators.SimpleDistance" twindowSize="0.005" tree="@tree" clockModel="@branchRates" rates="@ORCRates" weight="1"><kernel {K}/></operator>
  <operator id="ORCRootOperator2" spec="orc.consoperators.SmallPulley" dwindowSize="0.005" tree="@tree" clockModel="@branchRates" rates="@ORCRates" weight="1"><kernel {K}/></operator>
 </operator>
 <operator id="ORCRatesInternal" spec="beast.base.evolution.operator.AdaptableOperatorSampler" parameter="@ORCRates" tree="@tree" weight="20">
  <operator id="ORCInternalnodesOperator" spec="orc.consoperators.InConstantDistanceOperator" twindowSize="0.005" tree="@tree" clockModel="@branchRates" rates="@ORCRates" weight="1"><kernel {K}/></operator>
  <operator id="ORCRatesRandomWalk" spec="beast.base.inference.operator.kernel.BactrianRandomWalkOperator" parameter="@ORCRates" scaleFactor="0.1" weight="1"><kernelDistribution {K}/></operator>
  <operator id="ORCRatesScale" spec="beast.base.evolution.operator.kernel.BactrianScaleOperator" parameter="@ORCRates" scaleFactor="0.5" weight="1"><kernelDistribution {K}/></operator>
  <operator id="ORCSampleFromPrior_rates" spec="orc.operators.SampleFromPriorOperator" parameter="@ORCRates" np="1" prior2="@ORCRatePrior" weight="1"/>
 </operator>
 <operator id="pinvInterval" spec="beast.base.inference.operator.kernel.BactrianIntervalOperator" parameter="@proportionInvariant" scaleFactor="0.1" weight="2"/>
"""

for scenario in ("givnish", "zhang"):
    src = SRC / f"rad29_peq_{scenario}_combined_rateprior_unconstrained_template.xml"
    text = src.read_text()

    # 1. plastid-only sequences
    text, nseq = re.subn(r'(<sequence [^>]*value=")([^"]+)(")', slice_seq, text)
    assert nseq == 30, nseq

    # 2a. site model: add estimated proportion invariant
    old_site = '<parameter name="mutationRate" value="1.0" estimate="false"/>'
    assert text.count(old_site) == 1
    text = text.replace(old_site, old_site +
                        '<parameter id="proportionInvariant" name="proportionInvariant" value="0.5" lower="0" upper="1"/>')

    # 2b. clock model
    text, n = re.subn(r'<input id="branchRates" spec="UCRelaxedClockModel".*?</input>', ORC_CLOCK, text, count=1, flags=re.S)
    assert n == 1
    # state: rateCategories -> ORCRates; add pinv
    text = text.replace('<stateNode idref="rateCategories"/>',
                        '<parameter id="ORCRates" name="stateNode" value="1.0" dimension="58" lower="1e-100"/>'
                        '<stateNode idref="proportionInvariant"/>')
    assert 'id="ORCRates"' in text
    # ucldStdev initial value lived inside the old clock; redeclare it in state
    text = text.replace('<stateNode idref="ucldStdev"/>', '<parameter id="ucldStdev" name="stateNode" value="0.3" lower="0"/>')
    # ORC rate prior (lognormal mean 1, sd = ucldStdev); keep original ucldPrior unchanged
    text = text.replace('<distribution id="ucldPrior"',
                        '<distribution id="ORCRatePrior" spec="Prior" x="@ORCRates"><distr spec="LogNormalDistributionModel" '
                        'meanInRealSpace="true" S="@ucldStdev"><parameter name="M" value="1" estimate="false"/></distr></distribution>\n'
                        '   <distribution id="ucldPrior"', 1)

    # 2c. operators
    for op in ("clockScaler", "ucldScaler", "categoriesRandomWalk"):
        text, n = re.subn(rf'\s*<operator id="{op}"[^>]*/>', "", text, count=1)
        assert n == 1, op
    text = text.replace('\n <logger id="tracelog"', ORC_OPERATORS + ' <logger id="tracelog"', 1)

    # 3. chain length and logging
    text = text.replace('chainLength="60000000"', 'chainLength="100000000"', 1)
    text = text.replace('logEvery="5000"', 'logEvery="10000"')
    text = text.replace(f"rad_{scenario}_unconstrained_60m.$(seed)", f"rad_{scenario}_orc_plastid.$(seed)")
    text = text.replace('<log idref="gammaShape"/>',
                        '<log idref="gammaShape"/><log idref="proportionInvariant"/>'
                        '<log id="ORCRateStat" spec="beast.base.evolution.RateStatistic" branchratemodel="@branchRates" tree="@tree"/>', 1)

    for required in ('id="ingroupCalibration"', 'id="rootCalibration"', 'id="clockPrior"', 'ORCUpDown'):
        assert required in text, required
    assert "rateCategories" not in text and "pamMonophyly" not in text
    out = OUT / f"rad29_peq_{scenario}_orc_plastid_100m.xml"
    out.write_text(text)
    print(out, f"plastid sites={nuc_len} in {n_plastid} loci (dropped {total_len - nuc_len} nuclear sites)")
