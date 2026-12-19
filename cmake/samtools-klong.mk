# Loaded after the upstream Makefile. Keep its sources and object lists intact.
klong_makefile := $(lastword $(MAKEFILE_LIST))

bamtk.o: private CPPFLAGS += -Dmain=klong_samtools_main
# Minimap2 exports symbols with these same names.
bam_fastq.o: private CPPFLAGS += -Dseq_comp_table=klong_samtools_seq_comp_table
bam_sort.o: private CPPFLAGS += -Dks_heapmake_heap=klong_samtools_heapmake_heap \
                               -Dks_ksmall_heap=klong_samtools_ksmall_heap
bamtk.o bam_fastq.o bam_sort.o: $(klong_makefile)

libklong_samtools.a: $(AOBJS) $(LZ4OBJS) $(LIBST_OBJS) $(HTSLIB)
	$(AR) -rcs $@ $(AOBJS) $(LZ4OBJS) $(LIBST_OBJS)
