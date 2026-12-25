###Set up some paths
# not $(PWD): that is the directory of the calling shell
TOP = $(CURDIR)
###################make file for DPMJET with pythia################
EXE = BeAGLE
MAIN = user-eA3.0-5
#MAIN  = $(TOP)main

###################compiler - options#######################
# Every setting below can be given on the command line or in the
# environment, for instance:
#   make all FLUKA=/opt/fluka LHAPDF=/opt/lhapdf5 CERNLIB=/opt/cernlib
#
# The Fortran compiler. CXX is kept as the name used in the rules.
ifeq ($(origin FC),default)
FC = gfortran
endif
CXX = $(FC)
#
# gfortran 10 and later reject legacy code without these
GFORTRAN_MAJOR := $(shell $(FC) -dumpversion 2>/dev/null | cut -d. -f1)
LEGACYFLAGS := $(shell [ "$(GFORTRAN_MAJOR)" -ge 10 ] 2>/dev/null && \
                 echo -std=legacy -fallow-argument-mismatch)
#
CXXFLAGS ?= -c -g -Wall -m64 -fno-inline -fno-automatic -fno-align-commons \
            -Wno-unused-parameter -Wno-unused-dummy-argument -Wno-unused \
            $(LEGACYFLAGS)
# large commons: GOTPCREL relocations cannot be relaxed
LD = $(FC) -g -m64 -Wl,--no-relax

##################directories###############################

PYTHIA   = PYTHIA-6.4.28
PROGRAM  = dpmjet
PYQM = PyQM
RADGEN = radgen-6.4.28
RAPGAP ?= RAPGAP-3.302

#src, obj directory definition for
#pythia, pyqm and dpmjet radgen
PYTHIASRC = $(TOP)/$(PYTHIA)/
PYTHIAOBJ = $(TOP)/obj/$(PYTHIA)/
PYQMSRC = $(TOP)/$(PYQM)/
PYQMOBJ = $(TOP)/obj/$(PYQM)/
PROGRAMSRC = $(TOP)/src/
PROGRAMOBJ = $(TOP)/obj/$(PROGRAM)/
RADGENSRC = $(TOP)/$(RADGEN)/
RADGENOBJ = $(TOP)/obj/$(RADGEN)/

MAINOBJ = $(TOP)/obj/$(MAIN)
MAINSRC = $(TOP)/$(MAIN)

#####################RAPGAP#########################################
# Rapgap includes BASES51 (integration) & a dummy ARIADNE (libar4)
# It also includes a stripped down mini-CERNLIB (libmycern) Skip this one.
#
# The libraries are either copied to $(RAPGAP)/lib by hand (see README),
# or built from the RAPGAP source tree with
#   make rapgap RAPGAPSRC=/path/to/rapgap
# The source of RAPGAP 3.310 (https://gitlab.cern.ch/jung/rapgap) works:
# the common blocks that BeAGLE uses are those of 3.302.
RAPINC ?= $(RAPGAP)/include
LIBRAP ?= -L$(RAPGAP)/lib -lrapgap33 -lar4 -lbases
RAPGAPDIRS = rapgap actw gammapdf gluon h1qcd hardpom heracles466 nikzak \
             pdiss rho satrap sca sophia466 util
RAPFFLAGS ?= -c -O2 -fno-automatic -fno-backslash -ffixed-line-length-132 \
             $(LEGACYFLAGS) -w

#####################libraries######################################
#change the following library path according to the setting in
#your environment (defaults: BNL)
#
# FLUKA: either FLUKA 2011 (www.fluka.org: libflukahp.a and flukapro/)
# or CERN FLUKA 4 (fluka.cern: lib/libfluka.a and include/), which is
# recognized by its lib/libfluka.a. FLUINC and LIB2 can also be set
# directly, for instance to link a shared libfluka.so.
FLUKA ?= /afs/rhic/eic/PACKAGES/fluka-64
ifneq ($(wildcard $(FLUKA)/lib/libfluka.*),)
# FLUKA 4 names its include files dimpar.inc for '(DIMPAR)'
FLUKA4INC = $(TOP)/obj/flukapro
FLUINC ?= $(FLUKA4INC)
LIB2 ?= -L$(FLUKA)/lib $(shell $(FLUKA)/bin/fluka-config --lib 2>/dev/null || echo -lfluka)
FLUKA_EXTRA =
else
FLUINC ?= $(FLUKA)/flukapro
LIB2 ?= -L$(FLUKA) -lflukahp
# FLUKA 2011 has no FLMALC
FLUKA_EXTRA = $(TOP)/obj/flmalc_fluka2011.o
endif

# CERNLIB, or nanocernlib with
#   LIB1="-L... -lnanocernlib_mathlib -lnanocernlib_packlib"
# PDFLIB must not be linked: its PDFSET/STRUCTM would be used instead of
# those of LHAPDF.
CERNLIB ?= /cern64/pro
LIB1 ?= -L$(CERNLIB)/lib -lmathlib -lkernlib -lpacklib_noshift -ldl -lm
# LHAPDF 5 (for EPS09: STRUCTA, SETLHAPARM)
LHAPDF ?= /afs/rhic/eic
LIB3 ?= -L$(LHAPDF)/lib -lLHAPDF
#
# JLAB:
###OLD: FLUKA = /u/group/ldgeom/PACKAGES/fluka-64/
#LIB1 = -L/u/site/cernlib/x86_64_rhel6/2005/lib -lmathlib -lkernlib -lpacklib -ldl -lm
#LIB3 = -L/u/group/ldgeom/PACKAGES/LHAPDF-5.9.1-64BIT/lib -lLHAPDF

#####################include directories###########################
INCLUDE = $(TOP)/include

######################dependence rules#####################################
#pythia library
#get the stripped off file name list by patsubst
pythia_objects_ := $(patsubst %.f,%.o,$(notdir $(wildcard $(PYTHIASRC)*.f)))
#get the object file list which prefixed with the obj path directory
pythia_objects := $(patsubst %,$(PYTHIAOBJ)/%,$(pythia_objects_))

obj/libpythia6.a : $(pythia_objects)
	cd $(TOP)/obj; ar rcf libpythia6.a $(pythia_objects); ranlib libpythia6.a

#build the compiling rule for the source files
$(PYTHIAOBJ)/%.o : $(PYTHIASRC)%.f | dir_maker
	$(CXX) -c $(CXXFLAGS) -I$(INCLUDE) $< -o $@

#radgen library
radgen_objects_ := $(patsubst %.f,%.o,$(notdir $(wildcard $(RADGENSRC)*.f)))
radgen_objects := $(patsubst %,$(RADGENOBJ)/%,$(radgen_objects_))

obj/libradgen.a : $(radgen_objects)
	cd $(TOP)/obj; ar rcf libradgen.a $(radgen_objects); ranlib libradgen.a

$(RADGENOBJ)/%.o : $(RADGENSRC)/%.f | dir_maker
	$(CXX)  $(CXXFLAGS) -I$(INCLUDE) $< -o $@

#pyqm library
pyqm_objects_ := $(patsubst %.f,%.o,$(notdir $(wildcard $(PYQMSRC)*.f)))
pyqm_objects := $(patsubst %,$(PYQMOBJ)/%,$(pyqm_objects_))

obj/libpyqm.a : $(pyqm_objects)
	cd $(TOP)/obj; ar rcf libpyqm.a $(pyqm_objects); ranlib libpyqm.a

$(PYQMOBJ)/%.o : $(PYQMSRC)%.f | dir_maker
	$(CXX)  $(CXXFLAGS) -I$(INCLUDE) $< -o $@

#dpmjet library
dpmjet_objects_ := $(patsubst %.f,%.o,$(notdir $(wildcard $(PROGRAMSRC)*.f)))
dpmjet_objects := $(patsubst %,$(PROGRAMOBJ)/%,$(dpmjet_objects_))

obj/libdpmjet.a : $(dpmjet_objects)
	cd $(TOP)/obj; ar rcf libdpmjet.a $(dpmjet_objects); ranlib libdpmjet.a

$(PROGRAMOBJ)/%.o : $(PROGRAMSRC)%.f | dir_maker
	$(CXX)  $(CXXFLAGS) -I$(INCLUDE) -I$(RAPINC) -I$(FLUINC) $< -o $@

#main program object
$(MAINOBJ).o: $(MAINSRC).f | dir_maker
	cd $(TOP); $(CXX) $(CXXFLAGS) -I$(INCLUDE) -I$(FLUINC) $(MAIN).f  -o $@

all: dir_maker	$(EXE)

#generate subdirectories in obj/
.PHONY: all clean dir_maker rapgap
dir_maker: $(FLUKA4INC)
	mkdir -p $(TOP)/obj $(PYTHIAOBJ) $(PYQMOBJ) $(PROGRAMOBJ) $(RADGENOBJ)

#FLUKA 4 include files under their FLUKA 2011 names
$(TOP)/obj/flukapro:
	mkdir -p $@
	for f in $(FLUKA)/include/*.inc; do \
	  n=$$(basename $$f .inc | tr a-z A-Z); ln -sf $$f "$@/($$n)"; \
	done

$(TOP)/obj/flmalc_fluka2011.o: $(TOP)/src/fluka2011/flmalc.f
	mkdir -p $(TOP)/obj
	$(CXX) $(CXXFLAGS) $< -o $@

#RAPGAP libraries from the RAPGAP source tree $(RAPGAPSRC).
#Left out: pydata (the one of Pythia 6.4.28 is used). SFECFE is a copy of
#the FLUKA routine and PFTOPDG is also in LHAPDF 5: these two are made
#weak, so that those of FLUKA and LHAPDF are used when they are linked.
rapgap:
	test -d "$(RAPGAPSRC)/src/rapgap" || \
	  { echo "set RAPGAPSRC to the RAPGAP source tree"; exit 1; }
	mkdir -p $(TOP)/obj/rapgap/rg $(TOP)/obj/rapgap/bases $(TOP)/obj/rapgap/ar $(RAPGAP)/lib
	set -e; for d in $(RAPGAPDIRS); do \
	  for f in $(RAPGAPSRC)/src/$$d/*.F $(RAPGAPSRC)/src/$$d/*.f; do \
	    [ -f $$f ] || continue; \
	    case $$f in */pydata.[fF]) continue;; esac; \
	    b=$$(basename $$f); \
	    $(FC) $(RAPFFLAGS) -I$(RAPGAPSRC)/include -I$(RAPGAPSRC)/src/$$d \
	      $$f -o $(TOP)/obj/rapgap/rg/$${d}_$${b%.*}.o; \
	  done; \
	done
	set -e; for f in $(RAPGAPSRC)/bases51/*.f; do \
	  $(FC) $(RAPFFLAGS) -I$(RAPGAPSRC)/include -I$(RAPGAPSRC)/bases51 \
	    $$f -o $(TOP)/obj/rapgap/bases/$$(basename $${f%.f}).o; \
	done
	set -e; for f in $(RAPGAPSRC)/src/ariadne-dummy/*.f; do \
	  $(FC) $(RAPFFLAGS) $$f -o $(TOP)/obj/rapgap/ar/$$(basename $${f%.f}).o; \
	done
	cd $(RAPGAP)/lib && $(RM) librapgap33.a libbases.a libar4.a
	ar rcs $(RAPGAP)/lib/librapgap33.a $(TOP)/obj/rapgap/rg/*.o
	ar rcs $(RAPGAP)/lib/libbases.a $(TOP)/obj/rapgap/bases/*.o
	ar rcs $(RAPGAP)/lib/libar4.a $(TOP)/obj/rapgap/ar/*.o
	objcopy --weaken-symbol=pftopdg_ --weaken-symbol=sfecfe_ $(RAPGAP)/lib/librapgap33.a

#The linking sequence must be dpmjet, pyqm, pythia6, radge
#Since there is a dependence relationship
#dpmjet needs routines from pythia6, pythia6 needs routines from radge
#The fundamental one always comes later!!!!
$(EXE): $(MAINOBJ).o obj/libdpmjet.a obj/libpythia6.a obj/libradgen.a obj/libpyqm.a $(FLUKA_EXTRA)
	cd $(TOP); $(LD) -I$(INCLUDE) -I$(FLUINC) -I$(RAPINC) -o $(EXE) $(MAINOBJ).o \
	     -Lobj/ -ldpmjet -lpyqm $(LIBRAP) -Lobj -lpythia6 -lradgen \
				$(FLUKA_EXTRA) $(LIB1) $(LIB2) $(LIB3) $(LDLIBS)
#	-L/opt/gcc/4.6.3/lib64/
#	-Lobj/ -ldpmjet -L/afs/rhic/eic/PACKAGES/PYTHIA-RAD-CORR-32BIT/PYTHIA-6.4.28/ -lpythia6 -Lobj/ -lradgen -lpyqm \

#########################clean up utility##############################
clean:   
	rm -f $(EXE) core.* $(MAINOBJ).o $(PYTHIAOBJ)/*.o $(PROGRAMOBJ)/*.o $(PYQMOBJ)/*.o $(RADGENOBJ)/*.o obj/*.o obj/*.a

