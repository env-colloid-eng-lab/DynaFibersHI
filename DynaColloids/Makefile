# =========================
# Compiler
# =========================
FC = gfortran

# =========================
# Directories
# =========================
SRC_DIR = src
OBJ_DIR = obj
MOD_DIR = mod

# =========================
# Target
# =========================
TARGET = DynaColloids.exe

# =========================
# Flags (performance tuned)
# =========================
FFLAGS = -O3 -march=native -funroll-loops -flto -fopenmp -J$(MOD_DIR)

# Debug option (uncomment when needed)
# FFLAGS = -g -Wall -fcheck=all -fbacktrace -J$(MOD_DIR)

# =========================
# Source & Objects
# =========================
SRCS = \
	src/global_mod.f90 \
	src/periodic_mod.f90 \
	src/forces_mod.f90 \
	src/routine_mod.f90 \
	src/ngbbox_mod.f90 \
	src/hydrodynamic_mod.f90 \
	src/math_mod.f90 \
	src/pos_processing.f90 \
	src/set_mod.f90 \
	src/main.f90
OBJS = $(patsubst $(SRC_DIR)/%.f90,$(OBJ_DIR)/%.o,$(SRCS))

# =========================
# Default target
# =========================
all: $(TARGET)

# =========================
# Linking
# =========================
$(TARGET): $(OBJS)
	$(FC) $(FFLAGS) -o $@ $^

# =========================
# Compilation rule
# =========================
$(OBJ_DIR)/%.o: $(SRC_DIR)/%.f90 | $(OBJ_DIR) $(MOD_DIR)
	$(FC) $(FFLAGS) -c $< -o $@

# =========================
# Create directories
# =========================
$(OBJ_DIR):
	mkdir -p $(OBJ_DIR)

$(MOD_DIR):
	mkdir -p $(MOD_DIR)

# =========================
# Clean
# =========================
.PHONY: clean
clean:
	rm -rf $(OBJ_DIR) $(MOD_DIR) $(TARGET)
