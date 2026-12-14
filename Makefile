ROOTCFLAGS   := $(shell root-config --cflags)
ROOTLIBS     := $(shell root-config --libs) -lMinuit2
ROOTGLIBS    := $(shell root-config --glibs) -lMinuit2

SrcDir        = .
ObjDir        = .
DepDir        = ./deps
ExeDir        = .
$(shell mkdir -p $(DepDir))

PROGRAMS = $(notdir $(basename $(wildcard $(SrcDir)/*.cc)))

CXX           = g++
# Boost.Math needs C++14 or later; ROOT may require its own standard (root-config --cflags), which then takes precedence.
# Adding -march=native gives a few % more speed on the machine where the code is compiled.
CFLAGS        = -O3 -Wall -fPIC -std=c++17 -I$(SrcDir)
LD            = g++
LDFLAGS       = -O3
RFLAGS        = $(CFLAGS) $(ROOTCFLAGS)
RGLIBS        = $(ROOTGLIBS) $(SYSLIBS)

COMMON_SOURCES = $(wildcard $(SrcDir)/*.cpp)
COMMON_OBJECTS = $(addprefix $(ObjDir)/, $(addsuffix .o,$(notdir $(basename $(COMMON_SOURCES)))))
SOURCES = $(addprefix $(SrcDir)/,$(addsuffix .cc,$(PROGRAMS))) $(COMMON_SOURCES)
ALL_SOURCES = $(sort $(SOURCES))

.PHONY: all clean

all: $(addprefix $(ExeDir)/,$(addsuffix .exe, $(PROGRAMS)))

define COMPILE_TEMPLATE
-include $(DepDir)/$(notdir $(basename $(1))).d
$(ObjDir)/$(notdir $(basename $(1))).o: $(1)
	$(CXX) $(RFLAGS) -c -MD -MP -MF $(DepDir)/$(notdir $(basename $(1))).d $(1) -o $$@
endef
$(foreach source, $(ALL_SOURCES), $(eval $(call COMPILE_TEMPLATE,$(source))))

define FINAL_LINK_TEMPLATE
$(ExeDir)/$(1).exe: $(2) $(ObjDir)/$(1).o
	$(LD) $(LDFLAGS) $$^ $(RGLIBS) -o $$@
endef
$(foreach program, $(PROGRAMS), $(eval $(call FINAL_LINK_TEMPLATE,$(program),$(COMMON_OBJECTS))))

clean:
	@rm -f $(ExeDir)/*.exe $(ObjDir)/*.o $(DepDir)/*.d
