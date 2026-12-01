memalloc_src               := memalloc/dim_mod.f memalloc/modules.f memalloc/allocation.f 
cluster_gen_src            := $(wildcard cluster_gen/*.f)
common_sub_src             := $(wildcard common_sub/*.f)
renormalization_src        := $(wildcard renormalization/*.f)
phd_se_noso_nosp_nosym_src := $(wildcard phd_se_noso_nosp_nosym/*.f)

SRCS   = $(memalloc_src) $(cluster_gen_src) $(common_sub_src) $(renormalization_src) $(phd_se_noso_nosp_nosym_src)
MAIN_F = phd_se_noso_nosp_nosym/main.f
SO     = _phd_se_noso_nosp_nosym.so

include ../../../options.mk

# These two files USE the module of path_sampling.f: compile it first.
$(BUILDDIR)/phd_se_noso_nosp_nosym/pathop.o $(BUILDDIR)/phd_se_noso_nosp_nosym/phddif_se.o: | $(BUILDDIR)/phd_se_noso_nosp_nosym/path_sampling.o
