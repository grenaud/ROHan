
CXX      = g++ -std=c++11 #-g #-pg #-fpermissive #-g # -pg
LIBGAB   = ../lib/libgab/

#-MMD -MP make the compiler write a .d file next to every .o listing the headers that
#object depends on. Those .d files are pulled in at the bottom of this makefile so that
#editing a header rebuilds whatever includes it, instead of silently leaving a stale .o
CXXFLAGS = -Wall -lm -O3 -lz -I../lib/libgab/ -I../lib/libgab//gzstream/ -I../lib/samtools/ -I../lib/htslib/  -I../lib/libharu/include/   -MMD -MP -c
#htslib's configure auto-detects optional libraries and records the exact set its static
#library needs in htslib_static.mk. Ask it rather than guessing: libdeflate in particular is
#picked up whenever libdeflate-dev happens to be installed, and libhts.a then references
#libdeflate_crc32 and friends. A hardcoded list has no -ldeflate in it, so the link fails
#with "undefined reference to libdeflate_crc32" on exactly those machines and nowhere else.
#$(shell) inside a recursively expanded variable runs when the link recipe is expanded, which
#is after htslib has been built, so this works on a fresh clone too. The fallback is only for
#a tree where htslib has not been configured yet.
#htslib is built with --disable-libcurl (see the ../lib/htslib/libhts.a rule) so no -lcurl.
HTSLIB_STATIC_LIBS = $(shell sed -n 's/^HTSLIB_static_LIBS[ 	]*=[ 	]*//p' ../lib/htslib/htslib_static.mk 2>/dev/null)
HTSLIB_STATIC_LDFLAGS = $(shell sed -n 's/^HTSLIB_static_LDFLAGS[ 	]*=[ 	]*//p' ../lib/htslib/htslib_static.mk 2>/dev/null)
LDFLAGS  = -lgsl -lgslcblas $(if $(HTSLIB_STATIC_LIBS),$(HTSLIB_STATIC_LIBS),-llzma -lbz2 -lz -lpthread) $(HTSLIB_STATIC_LDFLAGS)
LDLIBS   = ../lib/samtools/bedidx.o ../lib/htslib/libhts.a ../lib/samtools/libst.a ../lib/samtools/libst.a

.PHONY: all static clean

all:  ../lib/libgab/libgab.a ../lib/libharu/src/.libs/libhpdf.a ../lib/htslib/libhts.a ../lib/samtools/bedidx.o ../bin/rohan refPlusSegToGeno sitesPlusGeno ref2DNAprof #testComp testCompCont

#$< and not $^: once the .d files are included, $^ would also hold every header this
#object depends on and they would end up on the compiler command line
%.o: %.cpp #../lib/libgab/libgab.a
	${CXX} ${CXXFLAGS} $< -o $@

#testComp:	testComp.o 
#	${CXX} -o $@ $^ $(LDLIBS) $(LDFLAGS)
#testCompCont:	testCompCont.o ../lib/libgab/libgab.a  
#	${CXX} -o $@ $^ $(LDLIBS) $(LDFLAGS)


refPlusSegToGeno:	refPlusSegToGeno.o ../lib/libgab/libgab.a   ../lib/libgab/gzstream/libgzstream.a
	${CXX} -o $@ $^ $(LDLIBS) $(LDFLAGS)

sitesPlusGeno:	sitesPlusGeno.o ../lib/libgab/libgab.a   ../lib/libgab/gzstream/libgzstream.a
	${CXX} -o $@ $^ $(LDLIBS) $(LDFLAGS)

#the LDLIBS members are order-only prerequisites: they must be built first but
#must stay out of $^, otherwise bedidx.o lands on the link line twice
../bin/rohan:       rohan.o PdfWriter.o Hmm.o HmmState.o HmmLikelihood.o RohMuEstimator.o HetRateMLE.o DataChunk.o DataToWrite.o GenoResults.o PositionResult.o miscfunc.o  GenomicWindows.o GenomicRange.o  ../lib/libgab/FastQObj.o ../lib/libgab/FastQParser.o ../lib/libharu/src/.libs/libhpdf.a ../lib/libgab/libgab.a  ../lib/libgab/gzstream/libgzstream.a  | ../lib/htslib/libhts.a ../lib/samtools/bedidx.o
	${CXX} -o $@ $^ $(LDLIBS) $(LDFLAGS)

static:       rohan.o PdfWriter.o Hmm.o HmmState.o HmmLikelihood.o RohMuEstimator.o HetRateMLE.o DataChunk.o DataToWrite.o GenoResults.o PositionResult.o miscfunc.o  GenomicWindows.o GenomicRange.o  ../lib/libgab/FastQObj.o ../lib/libgab/FastQParser.o ../lib/libharu/src/.libs/libhpdf.a ../lib/libgab/libgab.a  ../lib/libgab/gzstream/libgzstream.a  | ../lib/htslib/libhts.a ../lib/samtools/bedidx.o
	${CXX} -static -o ../bin/rohan $^ $(LDLIBS) $(LDFLAGS)

ref2DNAprof.o:	ref2DNAprof.cpp
	${CXX} ${CXXFLAGS} ref2DNAprof.cpp

ref2DNAprof:	ref2DNAprof.o ${LIBGAB}libgab.a  ${LIBGAB}gzstream/libgzstream.a
	${CXX} -o $@ $^ $(LDLIBS) $(LDFLAGS)

#--disable-libcurl drops htslib's remote (http/s3) file support, which rohan does
#not use, and keeps libcurl.a's dependency chain off the static link line
../lib/htslib/libhts.a:  ../lib/htslib/hts_internal.h
	cd ../lib/htslib/ && git submodule update --init --recursive && autoreconf -i && ./configure --disable-libcurl  && make && cd ../..

../lib/htslib/hts_internal.h:
	rm -rfv ../lib/htslib/
	git clone --recursive https://github.com/samtools/htslib.git ../lib/htslib/

#--without-curses is the point of running configure here. rohan links four objects out of
#samtools and testData/Makefile drives the samtools binary to build the simulated BAM, but
#nothing uses the interactive alignment viewer, which is the only part that wants ncurses.
#Built without configure, samtools hardcodes HAVE_CURSES into a generated config.h and the
#build then fails on any machine without the ncurses headers. This recipe also produces
#../lib/samtools/samtools, which "make test" needs. libhts.a is a prerequisite because
#samtools configures against it, so it must exist first even under make -j
../lib/samtools/bedidx.o:  ../lib/samtools/samtools.h ../lib/htslib/libhts.a
	cd ../lib/samtools/  && autoreconf -i && ./configure --without-curses --with-htslib=../htslib && make samtools libst.a bedidx.o && cd ../..

../lib/samtools/samtools.h:
	rm -rf ../lib/samtools/
	git clone --recursive https://github.com/samtools/samtools.git ../lib/samtools/

../lib/libgab/libgab.a:  ../lib/libgab/libgab.h
	cd ../lib/libgab/ &&  make libgab.a && make -C gzstream/ && cd ../..

../lib/libgab/libgab.h:
	rm -rfv ../lib/libgab/
	mkdir ../lib/libgab/
	git clone --depth 1 https://github.com/grenaud/libgab.git ../lib/libgab/

../lib/libharu/include/hpdf.h:
	rm -rf ../lib/libharu/
	mkdir ../lib/libharu/
	git clone  https://github.com/libharu/libharu.git ../lib/libharu/
	cd ../lib/libharu/ && 	git checkout 4ae1d5f4c84459f130bf1b1ef4c5c330af8eca5d && cd ../..

../lib/libharu/src/.libs/libhpdf.a: ../lib/libharu/include/hpdf.h
	cd ../lib/libharu/ && ./buildconf.sh --force && ./configure  --without-zlib --without-png && make

clean :
	rm -f *.o *.d testComp  testCompCont  refPlusSegToGeno sitesPlusGeno  testPrior  ../bin/rohan  ref2DNAprof

#header dependencies recorded by -MMD, absent on a clean tree which is why this is "-include"
-include $(wildcard *.d)


