#define MFEM_USE_DOUBLE

#include "mfem.hpp"
#include <fstream>
#include <iostream>
#include <memory>

using namespace std;
using namespace mfem;

struct SolverParameter {

  const char *mesh_file = "../data/star.mesh";

  int ref_levels = 2;
  int order = 2;

  // Air constant

  real_t density = 1.204;
  real_t cp = 1006;
  real_t lambda = 0.026 * 1e3;

  //----------------------------

  SolverParameter(int argc, char *argv[]) {

    OptionsParser args(argc, argv);

    args.AddOption(&mesh_file, "-m", "--mesh", "Mesh file to use.");

    args.AddOption(&ref_levels, "-r", "--refine",
                   "Number of times to refine the mesh uniformly.");
    args.AddOption(&order, "-o", "--order",
                   "Order (degree) of the finite elements.");

    args.AddOption(&density, "-d", "--density", "Density.");
    args.AddOption(&cp, "-cp", "--ccapicity", "Calorific capacity.");
    args.AddOption(&lambda, "-l", "--lambda", "Lambda Thermal Conductivity");

    args.Parse();
    if (!args.Good()) {
      args.PrintUsage(cout);
      exit(1);
    }
    args.PrintOptions(cout);
  }
};

class DataSaver {

  ParaViewDataCollection paraview_results;

public:
  DataSaver(GridFunction &, H1_FECollection &, Mesh &,
            const std::string &field_name);
  void SaveVTUData();
};

DataSaver::DataSaver(GridFunction &field, H1_FECollection &fec, Mesh &mesh,
                     const std::string &field_name)
    : paraview_results("SimulationResults", &mesh) {

  paraview_results.RegisterField(field_name, &field);
  paraview_results.SetLevelsOfDetail(fec.GetOrder());
}

void DataSaver::SaveVTUData() {
  paraview_results.SetCycle(0);
  paraview_results.SetTime(0.0);
  paraview_results.Save();
}

class FEMThermalConduction {

private:
  void SetTimeBoundaryConditions();
  void SetSpaceBoundaryConditions();

protected:
  double alpha;
  // Finite space
  Mesh mesh;
  H1_FECollection cell_function_base;
  FiniteElementSpace fespace;

  // Boundary conditions
  Array<int> bconditions;

  // Second member function
  ConstantCoefficient source_grid_function;
  LinearForm source_linear_form;

  // Temperature field
  GridFunction temperature_grid_function;
  BilinearForm heat_equation_differential_operator;

  // Discrete solution
  // O is differential operator matrix
  // T is temperature Vector
  // S is Internal Source Vector
  SparseMatrix O;
  Vector T, S;

  // solving
  Array<int> true_dof;

  // Solution writer
  DataSaver data;

public:
  FEMThermalConduction(SolverParameter parameters);

  void AssembleSystem();
  void Solve();
  void ExportData();

  ~FEMThermalConduction();
};

FEMThermalConduction::FEMThermalConduction(SolverParameter parameters)
    : mesh(parameters.mesh_file),
      cell_function_base(parameters.order, mesh.Dimension()),
      fespace(&mesh, &cell_function_base), source_grid_function(0.0),
      source_linear_form(&fespace), temperature_grid_function(&fespace),
      heat_equation_differential_operator(&fespace),
      data(temperature_grid_function, cell_function_base, mesh, "T") {

  // heat_equation_differential_operator.SetAssemblyLevel(AssemblyLevel::PARTIAL);

  this->alpha = parameters.lambda / (parameters.density * parameters.cp);

  cout << "The thermal diffusivity is " << this->alpha << "\n";

  cout << "The mesh will be refined to the level " << parameters.ref_levels
       << "\n";

  for (int lev = 0; lev < parameters.ref_levels; lev++) {

    mesh.UniformRefinement();
    fespace.Update();
    source_linear_form.Update();
    temperature_grid_function.Update();
    heat_equation_differential_operator.Update();

    cout << "Mesh refinement level is: \t" << lev << "\n";
  }

  cout << "Number of unknowns: " << fespace.GetTrueVSize() << endl;
  cout << "Mesh dimension: " << mesh.Dimension() << endl;

  cout << "Getting DOF\n";
  fespace.GetBoundaryTrueDofs(true_dof);
  cout << "DOF: " << true_dof.Size() << "\n";

  this->SetTimeBoundaryConditions();
  this->SetSpaceBoundaryConditions();

  this->AssembleSystem();

  this->Solve();
}

void FEMThermalConduction::SetTimeBoundaryConditions() {
  cout << "Setting time boundary conditions\n"
       << "Number of boundary attributes is " << mesh.bdr_attributes.Max()
       << "\n";

  ConstantCoefficient zero(0);
  Array<int> zeros(mesh.bdr_attributes.Max());
  zeros = 0;
  zeros[0] = 1;
  this->temperature_grid_function.ProjectBdrCoefficient(zero, zeros);

  cout << "Time boundary conditions are set\n";
}

void FEMThermalConduction::SetSpaceBoundaryConditions() {
  cout << "Setting space boundary conditions\n"
       << "Number of boundary attributes is " << mesh.bdr_attributes.Max()
       << "\n";

  ConstantCoefficient zero(0), one(1.0);
  Array<int> ones(mesh.bdr_attributes.Max()), zeros(mesh.bdr_attributes.Max());
  ones = 0, zeros = 0;
  ones[1] = 1, ones[3] = 1;
  zeros[2] = 1, zeros[4] = 1;
  this->temperature_grid_function.ProjectBdrCoefficient(zero, zeros);
  this->temperature_grid_function.ProjectBdrCoefficient(one, ones);

  cout << "Space boundary conditions are set\n";
}

void FEMThermalConduction::AssembleSystem() {

  cout << "Assembling source function\n";

  source_linear_form.AddDomainIntegrator(
      new DomainLFIntegrator(source_grid_function));
  source_linear_form.Assemble();

  cout << "Assembled source function\n";

  cout << "Assembling heat weak form\n";

  DenseMatrix space_diffusion(3, 3);
  space_diffusion = 0.0;
  space_diffusion(0, 0) = this->alpha;
  space_diffusion(1, 1) = this->alpha;
  MatrixConstantCoefficient space_tensor(space_diffusion);

  heat_equation_differential_operator.AddDomainIntegrator(
      new DiffusionIntegrator(space_tensor));

  Vector time_convection(3);
  time_convection = 0.0;
  time_convection(2) = 1;
  VectorConstantCoefficient time_vector(time_convection);

  heat_equation_differential_operator.AddDomainIntegrator(
      new ConvectionIntegrator(time_vector));

  heat_equation_differential_operator.Assemble();

  cout << "Assembled heat weak form\n";

  cout << "Forming linear system\n";

  heat_equation_differential_operator.FormLinearSystem(
      this->true_dof, this->temperature_grid_function, this->source_linear_form,
      this->O, this->T, this->S);

  cout << "Formed linear system\n";
}

void FEMThermalConduction::Solve() {
  mfem::GMRESSolver solver;
  mfem::GSSmoother prec;
  solver.SetPrintLevel(1);
  solver.SetAbsTol(1e-12);
  solver.SetRelTol(1e-8);
  solver.SetMaxIter(1500);
  solver.SetPreconditioner(prec);
  solver.SetOperator(this->O);
  solver.Mult(this->S, this->T);
  this->heat_equation_differential_operator.RecoverFEMSolution(
      this->T, this->S, this->temperature_grid_function);
}

void FEMThermalConduction::ExportData() { this->data.SaveVTUData(); }

FEMThermalConduction::~FEMThermalConduction() {}

int main(int argc, char *argv[]) {

  FEMThermalConduction simulation(SolverParameter(argc, argv));
  simulation.ExportData();

  return 0;
}
