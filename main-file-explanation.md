Here we explain how to build an MsFEM routine in FreeFEM with the macros provided by the various include files in [msfem_blocks](https://github.com/RBiezemans/MsFEM-in-FreeFEM/tree/master/msfem_blocks). 
In particular, we give a detailed explanation of the [main_LIN.edp](https://github.com/RBiezemans/MsFEM-in-FreeFEM/blob/master/main_LIN.edp) routine and its parallel counterpart [main_LIN_MPI.edp](https://github.com/RBiezemans/MsFEM-in-FreeFEM/blob/master/main_LIN_MPI.edp).
It is assumed that you have some familiarity with FreeFEM scripts and the use of macros in FreeFEM.
We refer to [this paper](http://doi.org/10.1016/j.jcp.2023.111914) for a precise description of the non-intrusive MsFEM algorithm whose code we discuss below.

# MsFEM-lin, sequential

### Initialization
The initialization of the MsFEM is carried out by including [init.idp] in the FreeFEM script. 
Before doing so, a number of properties related to the MsFEM routine need to be defined in the `main` file. First, 
```
string FEtype = "multiscale";
```
defines the 'finite element type'. 
Here the user must use between "multiscale" for a multiscale finite element method, and "P1" for a standard finite element method using piecewise affine elements.
This variable is used when [vffile.idp] is loaded to ensure compatibility with the `main` file.

Then we define a string that contains the type of local boundary conditions used in the MsFEM (either "Lin" for the P1 Lagrange space or "CR" for the P1 Crouzeix-Raviart space):
```
string bcType = "Lin";
```
It will be used to apply the correct type of boundary conditions in the online stage and to organize the output files of the MsFEM routine properly.

Next some variables and a macro are defined that are required only for compatibility with the MsFEM macros for parallelized scripts (see [below](#msfem-lin-parallel)).
These are thus always needed for any sequential MsFEM routine:
```
string nameMPI = "";
int iproc=0;
int nbproc=1; 
macro mpiReduce(a,b,c,d) cout << "WARNING: mpiReduce was erroneously called with sequential MsFEM" << endl //EOM
```

Only after this initial set-up can we include the file [init.idp]:
```
inclulde "msfem_blocks/init.idp"
```
This piece of FreeFEM script reads the parameters related to the PDE to be solved and to the MsFEM variant that will be used to approximate the solution of the PDE from [parameters.txt], reads the coefficients of the PDE from [pdefile.idp] and finally reads the variational formulation of the global and of the local (defining the basis functions of the MsFEM) problems. 
See [the dedicated description](#definition-of-the-pde-and-msfem-parameters).
Additionally, the fine and coarse mesh, variables to store the computed numerical correctors, the effective PDE for the online stage and everything related to output and error computation is defined here. 
The other files of the [msfem_blocks](https://github.com/RBiezemans/MsFEM-in-FreeFEM/tree/master/msfem_blocks) are also loaded, containing all macros to define the MsFEM below.


### Definition of the underlying coarse finite element space
We have to define for each MsFEM variant in which space the solution to the effective problem is to be computed. 
This is called the underlying P1 space in [this paper](http://doi.org/10.5802/crmeca.178).
For the MsFEM-lin, the underlying P1 space is the P1 Lagrange finite element space, defined in FreeFEM as follows:

```
fespace VH(TH,P1);
```

### Offline stage
There are two options to write the offline stage of the MsFEM routine.
You can compute the numerical correctors and effective coefficients on each mesh element from scratch and save them. 
When you are going to use the same numerical correctors again, you can load them from the previous run rather than recomputing them.
If you are also solving the same global problem (with the same effective coefficients), these are also loaded, and no computations are needed in the offline stage.
(However, note that the *online* computations related to integrations of the right-hand side of the PDE are also carried out by the macros that define the offline stage.)

The user of the [main_LIN.edp](https://github.com/RBiezemans/MsFEM-in-FreeFEM/blob/master/main_LIN.edp) script can decide which option of the offline stage to use by providing a command-line argument `-o` when launching the FreeFEM script.
It can take the (self-explanatory) values `compute` or `load` and defaults to `compute`.
It is stored in FreeFEM as the string variable `offlineMode` when [init.idp] is loaded.

Let us now explain how the offline stage is easily implemented in FreeFEM with the help of the macros that are loaded by [init.idp].
We start with the routine when `offlineMode == "compute"`:
```
if (offlineMode == "compute") 
{
    for(int i=0; i<VH0.ndof; i++) 
    { // Loop over all coarse mesh elements
        if (osCoef < osThr) 
        { // Local problems without oversampling
            localProblemsLIN(i,i)
        } 
        else 
        { // Local problems with oversampling
            localProblemsLINOS(i,i)
        }
    }
```

Let us pause here. 
`VH0` is the finite element space of piecewise constant functions on the coarse mesh defined in [init.idp].
Thus, there are `VH0.ndof` (`ndof` for *number of degrees of freedom*) coarse mesh elements.
The loop over `i` can thus be seen as a loop over each coarse mesh element.
On each mesh element, we need to select the correct type of local problem. 

In [offline_stage.idp], we defined 4 macros to do so: `localProblemsLIN`, `localProblemsLINOS`, `localProblemsCR` and `localProblemsCROS`. 
The first and the third correspond to the local problems without oversampling for the MsFEM-lin and the MsFEM-CR, respectively, and the other macros execute the oversampling technique. 
Each of these macros takes 2 arguments: the first argument is the index of the coarse mesh element for which the offline stage computations are to be executed; the second argument the index at which the numerical correctors and bubble function on the mesh element with index `i` should be stored in the internal data structures defined in [init.idp] (to be precise, these are `storeVc`, `storeVx`, `storeVy` and `storeB`).
The two arguments are only different in the case of [parallel MsFEM](#offline-stage-1).

The choice between the macros with and without oversampling is made based on the variable `osCoef` containing the homothety ratio for oversampling patches and the oversampling threshold `osThr`; see [parameters](#parameterstxt).

The macros for the offline computations take care of the computation of the numerical correctors, if required the bubble function, and then proceeds to the computation of all effective coefficients on this coarse mesh in question. 
The numerical correctors and bubble function are also saved for later use in internal data structures and external output files (both defined in [init.idp]).
For the effective coefficients, storage must be done later once the computations on all coarse mesh elements are complete.
This is done as follows:
```
    offlineEffectiveTensorsReduce
    offlineSaveEffectiveTensors 
} 
```
To explain these steps and understand why they are required, we need to think of parallel MsFEM. 
In that case, the local computations are distributed among difference processes and the effective coefficient on a given coarse mesh element is only known by the process on which it is computed. 
Yet this information must be assembled on a single process in order to solve the global effective problem later on. 
Gathering the computations of the effective coefficients on the main process is carried out by certain 'reduction' macros (that call the FreeFEM function `mpiReduce`). 
For compatibility reasons, we also need to introduce a reduction step for sequential MsFEM, which is `offlineEffectiveTensorsReduce`. 
Then the effective coefficients can also be saved externally for later use through the macro `offlineSaveEffectiveTensors`.

When the offline stage can be loaded from earlier computations (that is, when the user has specified `offlineMode=="load"`), the entire offline stage (and computations of the effective right-hand side) are organized by the macro `offlineLoad` from [offline_stage.idp]:
```
else if (offlineMode == "load") 
{
    offlineLoad
}
```
*To be done:* some words on specific storage locations.

### Online stage

### Post-processing: reconstruction of the multiscale solution and error computation

*To be done:* stress that oversampling, and CR, require the error to be computed element-wise.

### Definition of the PDE and MsFEM parameters

The files [parameters.txt], [pdefile.idp] and [vffile.idp] are read when [init.idp] is included in the MsFEM routine.
We explain now how these can be used to tune the PDE that is solved as well as the specific MsFEM approach that will be used to approximate the PDE.

#### [parameters.txt]

| Variable name | Options | Effect |
|--- |--- |--- |
| L | Positive real number | Size of the square domain on which the PDE is posed |
| N | Positive integer | Number of triangles on each side of the square domain to build the fine mesh |
| n | Positive integer | Number of triangles on each side of the square domain to build the coarse mesh <br> Should divide N |
| eps | Positive real number | Microscopic parameter in the definition of the PDE coefficients
| 2logalpha | Real number | $\log_2(\alpha)$, where $\alpha$ is the parameter used to define the order of the diffusion coefficient of the PDE
| theta | Real number | Parameter that can be used to define the direction of the advection field, e.g. the angle with the positive $x$-axis |
| cont | Positive real number | Parameter that can be used to define the contrast of the diffusion coefficient |
| osCoef | Positive real number | Homothety ratio for MsFEM with oversampling <br> No oversampling is used when its value is smaller than the threshold `osThr` set to 0.5 in [init.idp]
| glue | | Variable that selects the way of gluing oversampled MsFEM functions together
| | dof | For the MsFEM-lin, basis functions are continuous at the vertices of the coarse mesh <br> In general, this corresponds to [*DOF*-continuous oversampling](http://doi.org/10.5802/crmeca.178)
| | restrict | No continuity conditions are imposed, for details see [*DOF*-extended oversampling](http://doi.org/10.5802/crmeca.178) |
| strong_Dirichlet | | Variable to select the type of boundary conditions on the boundary of the global domain for the MsFEM-CR <br> *Must be 0 for the MsFEM-lin and for P1 methods* |
| | 0 | Weak boundary conditions in the sens of the average over the edge are used (WBC in my PhD thesis) |
| | 1 | Strong homogeneous Dirichlet conditions are used (ABC in my PhD thesis) |
| | 2 | The boundary conditions of the P1 CR element are preserved (VBC in my PhD thesis) |
| useB | | Variable to decide whether the MsFEM space is enriched with a bubble function on each coarse mesh element |
| | 0 | No bubbles are used |
| | 1 | Bubbles are used |
| treatB | | Variable that decides how bubbles are used in the MsFEM <br> *Must be out_system* when *useB=0* |
| | out_system | The coefficient in front of each bubble function is set to be the average of the right-hand side of the PDE in the mesh element in question |
| | in_system | A Galerkin projection is performed on the entire trial space to determine the coefficients in front of the bubble functions |
testMS | | Variable that determines the type of test functions that are used in the MsFEM <br> *The trial functions are always the MsFEM basis functions (possibly with a bubble function)* <br> *The test functions for the bubble degrees of freedom are always the bubbles computed in the offline stage* <br> *Must be 0 for P1 methods* |
| | 0 | P1 test functions are used, corresponding to the [Petrov-Galerkin MsFEM](http://doi.org/10.5802/crmeca.178) |
| | 1 | Multiscale test functions are used, corresponding to the [Galerkin MsFEM](http://doi.org/10.5802/crmeca.178) |
| | 2 | Multiscale test functions are used in the bilinear form of the discrete variational formulation, but P1 test functions in the linear form, corresponding to the [non-intrusive Galerkin MsFEM](http://doi.org/10.5802/crmeca.178) |

*To be done:* update description of `strong_Dirichlet` with link to my PhD thesis when available.


#### [pdefile.idp]
This file is to be written as a FreeFEM script and defines the coefficients that are used in the PDE.
All coefficients defined in this script must be scalar-valued, either real numbers or real-valued functions.

| Variable name | Description |
| --- | --- |
| nu | Diffusion coefficient (only one scalar coefficient can be defined) |
| bx | $x$-component of the advection field |
| by | $y$-component of the advection field |
| sigma | reaction coefficient |
| fRHS | function on the right-hand side of the PDE |
| rhsDescription | string that will accompany the output of the MsFEM routine |

#### [vffile.idp]
This piece of FreeFEM script defines the bilinear forms to be used for the local and global problems. 
Any such file must follow the format of [vffile_blank.idp](https://github.com/RBiezemans/MsFEM-in-FreeFEM/blob/master/variational_forms/vffile_blank.idp).
The bilinear forms are expressed as macros in terms of the macros `adif`, `aadv`, `aadvAdj`, `amass` and `asupg` that are defined in [init.idp]. 
Here you have the freedom to define the following problems:

| Macro | Used as bilinear form for |
| --- | --- |
| aComplete | the global discrete problem to be solved |
| aBasis | the local problems defining the basis functions | 
| aref | the continuous problem, and used to compute the reference solution ([main_REF.idp](https://github.com/RBiezemans/MsFEM-in-FreeFEM/blob/master/main_REF.edp))

We refer to the comments in [vffile_blank.idp](https://github.com/RBiezemans/MsFEM-in-FreeFEM/blob/master/variational_forms/vffile_blank.idp) for technical details about how to structure this file.


# MsFEM-lin, parallel

### Offline stage


[init.idp]: https://github.com/RBiezemans/MsFEM-in-FreeFEM/blob/master/msfem_blocks/init.idp 
[offline_stage.idp]: https://github.com/RBiezemans/MsFEM-in-FreeFEM/blob/master/msfem_blocks/offline_stage.idp
[parameters.txt]: https://github.com/RBiezemans/MsFEM-in-FreeFEM/blob/master/parameters.txt 
[pdefile.idp]: https://github.com/RBiezemans/MsFEM-in-FreeFEM/blob/master/pdefile.idp 
[vffile.idp]: https://github.com/RBiezemans/MsFEM-in-FreeFEM/blob/master/vffile.idp