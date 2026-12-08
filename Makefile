FC = gfortran
FFLAGS = -O3 -march=native -Wall -Wextra

TARGET = bvp_test
OBJS = precision_mod.o problem_mod.o shooting_mod.o grid_mod.o main.o

all: $(TARGET)

$(TARGET): $(OBJS)
	$(FC) $(FFLAGS) -o $@ $(OBJS)

precision_mod.o: precision_mod.f90
	$(FC) $(FFLAGS) -c $<

problem_mod.o: problem_mod.f90 precision_mod.o
	$(FC) $(FFLAGS) -c $<

shooting_mod.o: shooting_mod.f90 problem_mod.o precision_mod.o
	$(FC) $(FFLAGS) -c $<

grid_mod.o: grid_mod.f90 problem_mod.o precision_mod.o
	$(FC) $(FFLAGS) -c $<

main.o: main.f90 shooting_mod.o grid_mod.o problem_mod.o precision_mod.o
	$(FC) $(FFLAGS) -c $<

run: $(TARGET)
	./$(TARGET)
	python3 check_bvp.py

check:
	python3 check_bvp.py

report: run
	pdflatex -interaction=nonstopmode report.tex
	pdflatex -interaction=nonstopmode report.tex

clean:
	rm -f $(OBJS) $(TARGET) *.mod

cleanall: clean
	rm -f shoot_left.dat shoot_right.dat grid.dat plots.png
	rm -f report.aux report.log report.pdf

.PHONY: all run check report clean cleanall
