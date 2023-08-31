Here we explain how to build an MsFEM routine in FreeFEM with the macros provided by the various include files in [msfem_blocks](https://github.com/RBiezemans/MsFEM-in-FreeFEM/tree/master/msfem_blocks). 
In particular, we give a detailed explanation of the [main_LIN.edp] routine and its parallel counterpart [main_LIN_MPI.edp].
It is assumed that you have some familiarity with FreeFEM scripts and the use of macros in FreeFEM.
We refer to [this paper](http://doi.org/10.1016/j.jcp.2023.111914) for a succinct description of the non-intrusive MsFEM algorithm whose code we discuss below. 
Note that in addition to the MsFEM described there, we can also add bubble functions to the MsFEM space.

# MsFEM-lin, sequential

### Initialization

The initialization of the MsFEM is carried out by including [init.idp] in the FreeFEM script. 
Before doing so, a number of properties related to the MsFEM routine need to be defined in the `main` file. First, 
```
string FEtype = "multiscale";
```
defines the 'finite element type'. 
Here the user must choose between "multiscale" for a multiscale finite element method, and "P1" for a standard finite element method using piecewise affine elements.
This variable is used when [vffile.idp] is loaded to ensure compatibility with the `main` file.

Then we define a string that contains the type of local boundary conditions used in the MsFEM (either "Lin" for the P1 Lagrange space or "CR" for the P1 Crouzeix-Raviart space):
```
string bcType = "Lin";
```
<<<<<<< HEAD
It will be used to apply the correct type of boundary conditions in the [online stage](#online-stage) and to organize the output files of the MsFEM routine properly.
=======
It will be used to apply the correct type of boundary conditions in the [online](#online-stage) stage and to organize the output files of the MsFEM routine properly.
>>>>>>> a54b7a2bdd090e13fbaaf949106d2d481a906c8a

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
When including [init.idp], FreeFEM reads the parameters related to the PDE to be solved and to the MsFEM variant that will be used to approximate the solution of the PDE from [parameters.txt], reads the coefficients of the PDE from [pdefile.idp] and finally reads the variational formulation of the global and of the local (defining the basis functions of the MsFEM) problems. 
See [the dedicated description](#definition-of-the-pde-and-msfem-parameters).
Additionally, the fine and coarse mesh, all variables to store the computed numerical correctors, the effective PDE for the online stage and everything related to output and error computation is defined here. 
The other files of the [msfem_blocks](https://github.com/RBiezemans/MsFEM-in-FreeFEM/tree/master/msfem_blocks) are also loaded, containing all macros to define the different stages of the MsFEM below.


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

The user of the [main_LIN.edp] script can decide which option of the offline stage to use by providing a value for the command-line argument `-o` when launching the FreeFEM script.
It can take the (self-explanatory) values `compute` or `load` and defaults to `compute`.
Its value is stored in FreeFEM in the `string` variable `offlineMode` when [init.idp] is loaded.

Let us now explain how the offline stage is easily implemented in FreeFEM with the help of the macros that are loaded from [offline_stage.idp].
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
The loop over `i` can thus be used as a loop over each coarse mesh element.
On each mesh element, we need to solve the desired local problems to compute the numerical correctors (and possibly a bubble function). 

In [offline_stage.idp], we defined 4 macros for 4 different local problems: `localProblemsLIN`, `localProblemsLINOS`, `localProblemsCR` and `localProblemsCROS`. 
The first and the third macros correspond to the local problems without oversampling for the MsFEM-lin and the MsFEM-CR, respectively, and the other macros implement the oversampling technique. 
Each of these macros takes 2 arguments: the first argument is the index of the coarse mesh element for which the offline stage computations are to be executed; the second argument is the index at which the numerical correctors and bubble function on the mesh element with index `i` should be stored in the internal data structures defined in [init.idp] (to be precise, these are `storeVc`, `storeVx`, `storeVy` and `storeB`).
The two arguments should only be different in the case of [parallel MsFEM](#offline-stage-1).

The choice between the macros with or without oversampling is made based on the variable `osCoef` (containing the homothety ratio for oversampling patches) and the oversampling threshold `osThr`; see [parameters](#parameterstxt).

The macros for the offline computations take care of the computation of the numerical correctors, if required the bubble function, and then proceed to the computation of all effective coefficients on this coarse mesh element in question. 
The numerical correctors and bubble function are also saved for later use in internal data structures and external output files (both defined in [init.idp]).
For the effective coefficients, storage to external files must be done later once the computations on all coarse mesh elements are complete.
Hence, this is the next step of the code and is written down as follows:
```
    offlineEffectiveTensorsReduce
    offlineSaveEffectiveTensors 
} 
```
To explain these steps and understand why they are required, we need to think of [parallel MsFEM](#msfem-lin-parallel). 
In that case, the local computations are distributed among different processes and the effective coefficient on a given coarse mesh element is only known by the process on which it is computed. 
Yet this information must be collected on a single process in order to solve the global effective problem later on. 
Sending the computations of the effective coefficients to the main process is carried out by certain 'reduction' macros (that call the FreeFEM function `mpiReduce`). 
For compatibility reasons, we also need to introduce a reduction step for sequential MsFEM, which is `offlineEffectiveTensorsReduce`. 
Then the effective coefficients can finally be saved to external files for later use through the macro `offlineSaveEffectiveTensors`.

When the offline stage can be loaded from earlier computations (that is, when the user has given the option `-o=load` upon launching the script, thereby setting `offlineMode=="load"`), the entire offline stage (and computations of the effective right-hand side) is organized by the macro `offlineLoad` from [offline_stage.idp]:
```
else if (offlineMode == "load") 
{
    offlineLoad
}
```
The numerical correctors and effective coefficients are read from the same directory as where they are stored in the `"compute"` variant of the offline stage. 
A specific directory is automatically associated to each MsFEM variant based on the parameters read by `init.idp`. 
To see how these are named, I suggest you run the code a few times (with different [parameters.txt] and [vffile.idp] files) and see what the output looks like. 
Note, however, that changing the [pdefile.idp] does not affect the directory names and it may be wise to store your results in a separate folder before changing the [pdefile.idp].

### Online stage

There is one macro in [online_stage.idp] to solve the global problem of the MsFEM once the offline stage has been completed. 
As its arguments we need to provide the FreeFEM objects to which the solution of the problem will be stored.
This consists of one function in the underlying coarse space `VH` (as defined [above](#definition-of-the-underlying-coarse-finite-element-space)), and one piecewise constant function (thus of type `VH0`) in which the coefficient for the bubble function on each coarse mesh element is stored.
```
VH uH=0; // Solution in the coarse space
VH0 uB=0; // Coefficients of the bubble part
solveGlobalProblem(uH,uB)
```
Now the solution to the effective, global problem is stored in `uH` and `uB`.

### Post-processing: reconstruction of the multiscale solution and error computation

The (oscillatory) solution of the finite element method can be reconstructed using `uH` computed in the [online stage](#online-stage) and the numerical correctors and bubble functions computed in the [offline stage](#offline-stage).
This is done in the macro `postReconstructionError` in [post_processing.idp], where we use the reconstruction to use the error.
It is easily executed by:
```
postReconstructionError(uH,uB)
```
The only two arguments are the two objects containing the solution of the [online stage](#online-stage). 
Inside the macro, FreeFEM will look for a file containing the reference solution of the PDE at hand (specified in [vffile.idp](#vffileidp)), and launch a FreeFEM computation to compute the reference solution if it is not found.

It is important to note that the reconstructed solution should be built on an element-by-element basis and that any computations on the fine-scale approximation should also be executed element-by-element.
Indeed, the MsFEM approximation is in general **discontinuous**. 
(This is the case for the MsFEM-CR and for both the MsFEM-lin and MsFEM-CR with oversampling; only the MsFEM-lin without oversampling has the merit of yielding a continuous approximation, but is definitely not the most accurate method).
In this case, a global representation of the MsFEM solution cannot be constructed on the global fine mesh `Th` (defined in [init.idp]).

Finally, a macro to write the MsFEM approximation and error results to external files is available as `postWriteResults` in [post_processing.idp] and is also invoked by `postReconstructError`. 
In view of the above remark on discontinuity, we note that the global representation of the MsFEM approximation (stored in the variable `uHh` in [post_processing.idp] thathas been declared in `init.idp`) is incorrect on the interfaces of the coarse mesh. 
In particular, for further post-processing processing, the MsFEM approximation must always be recomputed and manipulated on an element-by-element basis.

### Definition of the PDE and MsFEM parameters

The files [parameters.txt], [pdefile.idp] and [vffile.idp] are read when [init.idp] is included in the MsFEM routine.
We explain now how these can be used to tune the PDE that is solved as well as the specific MsFEM approach that will be used to approximate the PDE.

#### [parameters.txt]

| Variable name | Options | Effect |
|--- |--- |--- |
| L | Positive real number | Size of the square domain on which the PDE is posed |
| N | Positive integer | Number of triangles on each side of the square domain to build the fine mesh |
| n | Positive integer | Number of triangles on each side of the square domain to build the coarse mesh <br> *Should divide N* |
| eps | Positive real number | Microscopic parameter in the definition of the PDE coefficients
| 2logalpha | Real number | $\log_2(\alpha)$, where $\alpha$ is the parameter used to define the size of the diffusion coefficient of the PDE
| theta | Real number | Parameter that can be used to define the direction of the advection field, e.g. the angle with respect to the positive $x$-axis |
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
| treatB | | Variable that controls how bubbles are used in the MsFEM <br> *Must be out_system* when *useB=0* |
| | out_system | The coefficient in front of each bubble function is set to be the average of the right-hand side of the PDE in the mesh element in question |
| | in_system | A Galerkin projection is performed on the entire trial space to determine the coefficients in front of the bubble functions |
testMS | | Variable that determines the type of test functions that are used in the MsFEM <br> *The trial functions are always the MsFEM basis functions (possibly with a bubble function)* <br> *The test functions for the bubble degrees of freedom are always the (multiscale) bubbles computed in the offline stage* <br> *Must be 0 for P1 methods* |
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
| fRHS | source term on the right-hand side of the PDE |
| rhsDescription | string that will accompany the output of the MsFEM routine (to describe the right-hand side of the problem) |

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

[vffile.idp] also defines the variable `vfname` which controls where the output of the MsFEM is stored on your computer. A directory is created with the name `results_[vfname]` collecting all output (except for the automatically created log files, and except for routines computing the reference solution).

We refer to the comments in [vffile_blank.idp](https://github.com/RBiezemans/MsFEM-in-FreeFEM/blob/master/variational_forms/vffile_blank.idp) for technical details on how to structure this file.


# MsFEM-lin, parallel

We now indicate what differences arise with respect to the sequential script explained above if one wishes to write an MsFEM routine that can be distributed over multiple processes.
To this end, we have designed a number of macros that use the [MPI interface of FreeFEM](https://doc.freefem.org/documentation/parallelization.html).
In particular, the `mpiReduce` function is used at multiple occasions.

### Initialization 

The initialization of the parallel MsFEM routine [main_LIN_MPI.edp] takes the following form:
```
string FEtype = "multiscale";
string bcType = "Lin"; 
// MPI setup
string nameMPI = "_MPI";
mpiComm comm(mpiCommWorld,0,0);
int nbproc = mpiSize(comm); //number of processes in parallel
int iproc = mpiRank(comm); //current process

include "msfem_blocks/init.idp"
mpiBarrier(comm); //all processes must wait for the main process to finish some actions (e.g. creating directories)

fespace VH(TH,P1);
```
The MPI setup is new.
It defines the *communication world* `comm` through which the different processes can communicate. 
In particular, it is passed as an argument to the occurrences of `mpiReduce` in many macros. 
We also define a variable for the number of processes of total processes (`nbproc`; this contains the same value on each process), and one to indicate the number associated to the current process (`iproc`; this variable will thus contain a different value on each different process). 
`iproc` is used in the [offline stage](#offline-stage-1) to allocate the offline computations on the coarse mesh elements to different processes. 

Also note the `mpiBarrier` after including [init.idp] (which, by the way, is the same [init.idp] file as for [sequential MsFEM](#msfem-lin-sequential)), which indicates that each process should wait until the other processes have completed this task before they proceed.
This is required because some tasks (e.g. defining the output directories) are executed only once, on the main process, but their effect is also needed by the other processes.

The [definition of the underlying coarse finite element space](#definition-of-the-underlying-coarse-finite-element-space) is unchanged:
```
fespace VH(TH,P1);
```

### Offline stage

Let us now have a look at the offline stage:
```
if (offlineMode == "compute") 
{
    int countOffline=0; //counter for the number of triangles treated in the offline stage on the current process
    for(int i=0; i<VH0.ndof; i++) 
    {
        if (iproc == i%nbproc) 
        { // Loop over all coarse mesh elements
            if (osCoef < osThr) 
            { // Local problems without oversampling
                localProblemsLIN(i,countOffline)
            } 
            else 
            { // Local problems with oversampling
                localProblemsLINOS(i,countOffline)
            }
            countOffline++;
        }
    }
    offlineEffectiveTensorsReduceMPI
    offlineSaveEffectiveTensors
    mpiBarrier(comm);
} 
else if (offlineMode == "load") 
{
    offlineLoad
    mpiBarrier(comm);
}
```
The first difference with [sequential MsFEM](#offline-stage) is the introduction of the variable `countOffline`.
It counts the number of coarse triangles treated by the current process.
This is needed to store the computations of the offline stage efficiently (in the variables `storeVc`, `storeVx`, `storeVy` and `storeB` declared in [init.idp], which will contain different values on each process depending on the coarse mesh elements treated). 
Indeed, the macros `localProblemsLIN` and `localProblemsLINOS` now take this new variable as their second argument, in contrast to the [sequential offline stage](#offline-stage). 
The first argument is unchanged.
`countOffline` is increased by 1 each time an offline computation is completed on a given coarse triangle by the current process.
It is therefore much smaller than `i`. 

After all numerical correctors, bubble functions and effective coefficients are computed on all coarse mesh elements by the different processes, each process needs to communicate its effective coefficients to the main process.
This is done through the macro `offlineEffectiveTensorReduceMPI`. 
Then the effective coefficients can be saved to external files with `offlineSaveEffectiveTensors`, the same as for [sequential MsFEM](#msfem-lin-sequential), which will only require action by the main process.

The `offlineLoad` macro is again used here for the second option for the offline stage.
This macro was specifically designed to be compatible with both sequential and parallel MsFEM.

### Online stage

Writing the online stage starts in exactly the same way as for [sequential MsFEM](#online-stage):
```
VH uH=0; // Solution in the coarse space
VH0 uB=0; // Coefficients of the bubble part
solveGlobalProblem(uH,uB)
```
The macro `solveGlobalProblem` will, by construction, only solve the global problem on the main process. 
This is the only process with knowledge of the effective coefficients of all other processes and therefore the only processes that is suitable for solving the global problem.

The post-processing steps (fine-scale reconstruction, error computations) will again be distributed over all available processes that were also used in the offline stage.
Note that this is unavoidable, since only each process knows the values of the numerical correctors and bubble functions that it has computed. 
So before we can move on, the output of the global problem has to be sent to the other processes.
This is done as follows:

```
mpiBarrier(comm); //only the main process computes the solution, and the others wait
if (iproc==0) { 
    for (int i=1; i<nbproc; i++) { 
        Send(processor(i,comm), uH[]);
        Send(processor(i,comm), uB[]);
    }
}
if (iproc>0) {
    Recv(processor(0,comm), uH[]); 
    Recv(processor(0,comm), uB[]);
}
```
The first `if` statement contains actions for the main process only and gives the task to send `uH` and `uB` to the other processes (or rather their vector representations `uH[]` and `uB[]`).
The second `if` statement is entered only on the other processes and amounts to saying that the information sent by the main process is to be stored in `uH` and `uB` (again, their vector representations in fact).

### Post-processing
The same post-processing steps as for the [sequential script](#post-processing-reconstruction-of-the-multiscale-solution-and-error-computation) can be executed. 
As explained above, each computation involving the fine-scale solution must be distributed over all processes again. 
This has been done in the macro `postReconstructionErrorMPI`:
```
postReconstructionErrorMPI(uH,uB)
```
The arguments are, as for [sequential MsFEM](#post-processing-reconstruction-of-the-multiscale-solution-and-error-computation) the output of the global problem, which now contain the same values on all processes. 
When local computations distributed over all process are to be combined, e.g. to compute the error over the entire domain, the function `mpiReduce` is again invoked inside `postReconstructionErrorMPI` to combine the partial computations of the different processes on the main process.


[main_LIN.edp]: https://github.com/RBiezemans/MsFEM-in-FreeFEM/blob/master/main_LIN.edp
[main_LIN_MPI.edp]: https://github.com/RBiezemans/MsFEM-in-FreeFEM/blob/master/main_LIN_MPI.edp
[init.idp]: https://github.com/RBiezemans/MsFEM-in-FreeFEM/blob/master/msfem_blocks/init.idp 
[offline_stage.idp]: https://github.com/RBiezemans/MsFEM-in-FreeFEM/blob/master/msfem_blocks/offline_stage.idp
[online_stage.idp]: https://github.com/RBiezemans/MsFEM-in-FreeFEM/blob/master/msfem_blocks/online_stage.idp
[post_processing.idp]: https://github.com/RBiezemans/MsFEM-in-FreeFEM/blob/master/msfem_blocks/post_processing.idp
[parameters.txt]: https://github.com/RBiezemans/MsFEM-in-FreeFEM/blob/master/parameters.txt 
[pdefile.idp]: https://github.com/RBiezemans/MsFEM-in-FreeFEM/blob/master/pdefile.idp 
[vffile.idp]: https://github.com/RBiezemans/MsFEM-in-FreeFEM/blob/master/vffile.idp