PROGRAM       = main_reduced

version       = JTKT
CXX           = g++
CXXFLAGS      = -g -O3 -Wall -Wno-deprecated -I/scratch/project_2003154/hydro/hdf5/include -D$(version)
LD            = g++
LDFLAGS       = -lhdf5 -lhdf5_cpp -lz -L/scratch/project_2003154/hydro/hdf5/lib

CXXFLAGS     += $(shell jcorran-config-inc)
LDFLAGS      += $(shell jcorran-config-lib)
SOFLAGS       = -shared
#############################################
# -bind_at_load helps to remove linker error
############################################
CXXFLAGS += $(shell root-config --cflags)
LDFLAGS += $(shell root-config --libs)

MAIN = main_reduced.cpp

all: $(PROGRAM)

$(PROGRAM): $(OBJS) $(MAIN)
	@echo "Linking $(PROGRAM) ..."
	$(CXX) -lPhysics -L$(PWD) $(MAIN) $(CXXFLAGS) $(OBJS) $(LDFLAGS) -o $(PROGRAM)
	@if [ -e JCORRANdict_rdict.pcm ]; then rm JCORRANdict_rdict.pcm; fi
	@ln -s $(shell jcorran-config-path)/lib/JCORRANdict_rdict.pcm JCORRANdict_rdict.pcm # IMPORTANT
	@echo "done"

%.cxx:
%: %.cxx
	$(LINK.cc) $^ $(CXXFLAGS) $(LOADLIBES) $(LDLIBS) -o $@

%.o: %.cxx %.h
	$(COMPILE.cc) $(OUTPUT_OPTION) $<


clean:
	rm -f $(OBJS) core *dict* $(PROGRAM).o *.d $(PROGRAM) $(PROGRAM).sl

cl:
	clean $(PROGRAM)

