###############################################################################
#
#   make all
#       Run all Python tests.
#
#   make no-timing
#       Run all Python tests, with the exception of the timing/accuracy
#       routines.
#
#   make clean
#       Remove compiled Python files and output.
#
###############################################################################

PYTHON = python

SHELL=/bin/sh

.PHONY: all clean

EXAMPLES = \
	ClassInterface/ClassExample.py \
	ClassInterface/WindowExample.py \
	ClassInterface/TestExpandPoints.py \
	GlobalSpectralAnalysis/GlobalSpectralAnalysis.py \
	IOStorageConversions/SHConversions.py \
	IOStorageConversions/SHStorage.py \
	LocalizedSpectralAnalysis/SHMultitaperSE.py \
	LocalizedSpectralAnalysis/SHWindowsBiasOther.py \
	SHRotations/SHRotations.py \
	GravMag/TestGrav.py \
	GravMag/TestCT.py \
	Other/TestOther.py \
	TestLegendre/TestLegendre.py \
	Backends/TestBackends.py \
	TimingAccuracy/TimingAccuracyDH.py \
	TimingAccuracy/TimingAccuracyDHC.py \
	TimingAccuracy/TimingAccuracyGLQ.py \
	TimingAccuracy/TimingAccuracyGLQC.py \
	$(EMPTY)

EXAMPLES-NO-TIMING = \
	ClassInterface/ClassExample.py \
	ClassInterface/WindowExample.py \
	ClassInterface/TestExpandPoints.py \
	GlobalSpectralAnalysis/GlobalSpectralAnalysis.py \
	IOStorageConversions/SHConversions.py \
	IOStorageConversions/SHStorage.py \
	LocalizedSpectralAnalysis/SHMultitaperSE.py \
	LocalizedSpectralAnalysis/SHWindowsBiasOther.py \
	SHRotations/SHRotations.py \
	GravMag/TestGrav.py \
	GravMag/TestCT.py \
	Other/TestOther.py \
	TestLegendre/TestLegendre.py \
	Backends/TestBackends.py \
	$(EMPTY)

define run-example
# Create a phony rule to run each example.
$(addsuffix .phony,$1):
	cd $(dir $1) ; $(PYTHON) ./$(notdir $1)

.PHONY: $(addsuffix .phony,$1)
endef

$(foreach example,$(EXAMPLES),$(eval $(call run-example,$(example))))

all: $(addsuffix .phony, $(EXAMPLES))

no-timing: $(addsuffix .phony, $(EXAMPLES-NO-TIMING))

clean:
	@-rm -f $(addsuffix *.pyc, $(dir $(EXAMPLES)))
	@-rm -rf $(addsuffix __pycache__, $(dir $(EXAMPLES)))
	@-rm -f $(addsuffix *.png, $(dir $(EXAMPLES)))
