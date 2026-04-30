# Compiler choice
FC = gfortran

# Compiler flags
FFLAGS = -Wall -O3 -floop-nest-optimize
#FFLAGS = -Wall -fbacktrace -fcheck=all

# Source files directory
SRC_DIR = src

# Object files directory
OBJ_DIR = obj

# Executable name
TARGET = DynaColloids.exe

# List of source files
SRCS = $(wildcard $(SRC_DIR)/*.f90)

# List of object files (automatically generated from source files)
OBJS = $(patsubst $(SRC_DIR)/%.f90, $(OBJ_DIR)/%.o, $(SRCS))

# Main target
$(TARGET): $(OBJS)
	$(FC) $(FFLAGS) -o $@ $^

# Rule for generating object files
$(OBJ_DIR)/%.o: $(SRC_DIR)/%.f90 | $(OBJ_DIR)
	$(FC) $(FFLAGS) -c -o $@ $<

# Create the object directory if it doesn't exist
$(OBJ_DIR):
	mkdir -p $(OBJ_DIR)

# Clean target
.PHONY: clean
clean:
	rm -f $(OBJ_DIR)/*.o $(TARGET)
