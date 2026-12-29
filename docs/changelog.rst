=========
Changelog
=========

This page is for changes introduced in versions 3.x of Capytaine.
For older changelogs, see:

.. toctree::
   :maxdepth: 1

   changelog_from_2_to_3
   changelog_before_2

.. contents::
   :local:
   :depth: 1
   :backlinks: none

-------------------------------
New in version 3.2 (2026-??-??)
-------------------------------

Bug fixes
~~~~~~~~~

* Fix :func:`~capytaine.io.wamit.export_to_wamit` writing the transpose of the added mass and radiation damping matrices in the ``.1`` file: the ``I`` column is now the influenced dof and the ``J`` column the radiating dof, as in WAMIT. These matrices are symmetric in theory, so for a solver output the error was limited to their small numerical asymmetry. (:issue:`1006`)

* :func:`~capytaine.io.xarray.save_dataset_as_netcdf` stores the name of a single body as a char array instead of a scalar string, which could not be read by some third-party tools such as BEMRosetta.

* **Symmetries**

   * The vertex indices in ``faces`` of :class:`~capytaine.meshes.symmetric_meshes.ReflectionSymmetricMesh` and :class:`~capytaine.meshes.symmetric_meshes.RotationSymmetricMesh` used to be wrong, for all the faces but the ones of the first half or wedge.
     This affected:

     * The resolution with a ``ReflectionSymmetricMesh`` whose half is a ``RotationSymmetricMesh``, which silently returned wrong results.
       It was documented as not implemented, but recommended by an outdated warning (now removed, see below).
       Results computed with such a mesh in versions 3.0 and 3.1 should be recomputed.
       They are now correct, although only the plane symmetry is used to speed up the computation.
       The results with the other symmetries were correct.

     * The waterline data (``edges_waterline``, ``waterline_edges_centers``...) and the export to vedo.

     * The connected components of a symmetric mesh made of several separate bodies, which can change the estimate of the first irregular frequency and the lowest position of the lid.

   * :class:`~capytaine.bodies.multibodies.Multibody` composed of a single :class:`~capytaine.meshes.symmetric_meshes.RotationSymmetricMesh` could not be defined, causing issues when filling datasets even for single body problems.

   * Joining two :class:`~capytaine.meshes.symmetric_meshes.RotationSymmetricMesh` with opposite axes, such as a mesh and a mirrored one, discards the symmetry (with a warning). The metadata of the second mesh were associated with the wrong faces.

   * Fix several transformations of :class:`~capytaine.meshes.symmetric_meshes.ReflectionSymmetricMesh` and :class:`~capytaine.meshes.symmetric_meshes.RotationSymmetricMesh`, which silently returned a wrong mesh:

     * a ``RotationSymmetricMesh`` was not moved by a translation along ``y`` with a negative value, such as ``translated_y(-10.0)``;
     * clipping a ``ReflectionSymmetricMesh`` with a vertical plane parallel to its symmetry plane returned the whole mesh or an empty mesh, and the symmetry was lost when clipping with a vertical plane orthogonal to it. Clipping with an horizontal plane, such as with ``immersed_part``, was correct (:issue:`1018`);
     * the metadata of the faces were associated with the wrong faces when joining nested symmetric meshes;
     * the argument ``name`` of ``copy`` was ignored.

   * Remove an outdated warning about :class:`~capytaine.meshes.symmetric_meshes.RotationSymmetricMesh` with ``n>4`` made of a :class:`~capytaine.meshes.symmetric_meshes.ReflectionSymmetricMesh`: this dihedral symmetry is supported for any ``n``. Also fix the examples of nested symmetries in the user manual.

* No warning suggesting to use infinite depth in deep water for infinite frequency (zero wavelength).

* Body transformations ``translated``, ``rotated`` or ``mirrored`` used to leave some dofs unchanged.
  Dofs are now consistently always updated.
  For instance, after mirroring through ``yOz``, ``Surge`` becomes the translation towards :math:``-x``.
  A ``NotImplementedError`` is raised if some dof can't be transformed.
  User-defined subclasses of ``AbstractDof`` should implement the method ``transformed`` to allow body transformations with their dof.
  Also :meth:`FloatingBody.mirrored <capytaine.bodies.bodies.FloatingBody.mirrored>` now accepts a ``name`` like the other transformations.

* Exporting pressure (resp. sources or potential) field in the dataset does not fail when zero or infinite frequency is in the test matrix.
  Exported values are zero or infinity (keeping the sign of the real and imaginary parts). The fields :math:`p/\omega^2` (resp. :math:`\sigma/\omega` or :math:`\phi/\omega`) have a finite value (see also :doc:`post_pro` and example B8), but they are still not automatically exported in the dataset. (:issue:`1008`, :pull:`1014`)

* :meth:`~capytaine.bem.solver.BEMSolver.fill_dataset` with a ``theta`` coordinate (and :func:`~capytaine.io.xarray.kochin_data_array`) is not interrupted when the Kochin function cannot be computed for some results (failed resolution, zero or infinite frequency, sources not stored).
  NaN is stored for these results and a warning is logged.
  :func:`~capytaine.post_pro.kochin.compute_kochin` raises a ``ValueError`` for zero and infinite frequencies.

* The waterline of a mesh is made of the edges of the faces lying on the free surface. The diagonal of a warped face with only two opposite vertices on the free surface is not included anymore, and all the edges of a face with more than two vertices on the free surface are found.
  The mesh is assumed to be clipped at the free surface, as before.

* :func:`~capytaine.post_pro.rao.rao` does not fail with a ``LinAlgError`` when the transfer function is singular for some cases, such as zero frequency for a freely floating body. NaN is returned for these cases and a warning is logged. (:issue:`1009`)

* :func:`~capytaine.post_pro.mean_drift_force.compute_near_field_mean_drift_force` does not fail when zero or infinite frequency (or a non-finite RAO, e.g. from a failed resolution) is in the inputs. NaN is returned for these frequencies and a warning is logged.

* Fix a regression introduced in version 3.0: the radius of a face (``faces_radiuses``) is again the largest distance between its center and its vertices, as in version 2, instead of the distance to its first vertex.
  Results on meshes with irregular faces depended on the order of the vertices: for instance, the interactions between two bodies mirror images of each other were not exactly symmetric.
  They can be slightly different from versions 3.0 and 3.1, as well as the warnings about the mesh resolution and the automatically generated lids.

* Mirroring a mesh keeps the centers and the areas of its non-planar quadrilateral faces (which are not officially supported).

* Fix wrong moments of inertia in :meth:`~capytaine.bodies.bodies.FloatingBody.compute_rigid_body_inertia` for a mesh clipped at the free surface (such as the output of ``immersed_part()``) when the rotation center is not at :math:`z=0`.

* :meth:`~capytaine.bodies.bodies.FloatingBody.compute_rigid_body_inertia` logs a warning when the center of mass of the body is not the centroid of its mesh, since the moments of inertia are computed assuming a uniform density. This limitation is now documented in :doc:`user_manual/hydrostatics`.

-------------------------------
New in version 3.1 (2026-11-30)
-------------------------------

Major changes
~~~~~~~~~~~~~

* **Mean drift force**:

   * Add :func:`~capytaine.post_pro.mean_drift_force.compute_near_field_mean_drift_force` to compute the mean drift force, for any dofs of a :class:`~capytaine.bodies.bodies.FloatingBody` or a :class:`~capytaine.bodies.multibodies.Multibody` (rigid body motions or generalized modes with a gradient of motion). See :doc:`user_manual/post_pro` and cookbook example B9 for details. (:pull:`871`, :pull:`970`)

   * :func:`~capytaine.post_pro.mean_drift_force.compute_near_field_mean_drift_force` has an optional parameter ``output_pressure`` allowing to return second-order pressure field on the hull and waterline fields. See cookbook example B10 for an example of use. (:pull:`949`, :pull:`959`)

   * The near field mean drift force can be exported to WAMIT's `.9` file format. (:pull:`909`)

   * Add :func:`~capytaine.post_pro.mean_drift_force.compute_far_field_mean_drift_force` compute the far-field mean drift force with inputs and outputs similar to the new :func:`~capytaine.post_pro.mean_drift_force.compute_near_field_mean_drift_force`.
     The former :func:`~capytaine.post_pro.mean_drift_force.far_field_mean_drift_force` is deprecated but still returns the same output as in version 3.0.

* **More data in xarray dataset**:

   * :func:`~capytaine.io.xarray.assemble_dataset` and :meth:`~capytaine.bem.solver.BEMSolver.fill_dataset` can now include in the output dataset the pressure field on the hull as well as the source distribution for the indirect solver or the potential field for the direct solver.

     * ``assemble_dataset(results)`` includes them automatically if they are available in the ``results``, that is if :meth:`~capytaine.bem.solver.BEMSolver.solve` or :meth:`~capytaine.bem.solver.BEMSolver.solve_all` were run with ``keep_details=True``.

     * :meth:`~capytaine.bem.solver.BEMSolver.fill_dataset` has a new keyword argument ``keep_details`` (default: ``False``, to limit the memory usage) to keep the mesh data after the BEM resolutions and thus pass them to :func:`~capytaine.io.xarray.assemble_dataset`.

   See :doc:`user_manual/post_pro` for more details. (:pull:`945`)

   * The ``mesh=True`` option of :func:`~capytaine.io.xarray.assemble_dataset` and :meth:`~capytaine.bem.solver.BEMSolver.fill_dataset` now stores the full mesh of the hull (and lid, if any) and the dofs of the body in the dataset, as the variables ``mesh_hull_vertices``, ``mesh_hull_faces_centers``, ``mesh_lid_vertices``, ``mesh_lid_faces_centers``, ``dof_motion`` and ``dof_gradient_of_motion``. See :doc:`user_manual/post_pro` for more details. (:pull:`947`)
     Symmetries are currently not supported, the stored mesh is the full unfolded mesh.

* Add a :class:`~capytaine.bodies.dofs.CustomDof` to define **generalized body mode**.
  The legacy style of defining a dof with an array of motions allowed that already, but this new interface also allows optionally to give the gradient (actually jacobian) of the motion which is useful for hydrostatics, forward speed and second-order forces.
  Passing the ``divergence`` parameter to :meth:`~capytaine.bodies.hydrostatics.compute_hydrostatic_stiffness` is discouraged in favor of this new construct.
  See the *Internals* section below for more information about refactoring of the ``dofs`` module.
  (:pull:`939`)

Minor changes
~~~~~~~~~~~~~

* **Build**:

   * The Fortran core is compiled with OpenMP on macOS, such that the computation of the interaction matrices is parallelized on all platforms. (:pull:`596`)

   * Support Pandas 3: remove the upper bound on the version of Pandas. (:issue:`756`, :pull:`982`)

   * Build wheels for Linux on aarch64 (ARM64), such as AWS Graviton instances or Linux containers on Apple Silicon Macs. (:pull:`986`)

* **Performance**:

   * Velocity computation post-processing (for forward speed or mean drift force) now computes the velocity on small chunks of mesh at a time, to avoid large memory usage. (:pull:`985`)

   * With ``linear_solver="gmres"`` and a mesh with symmetries, the right-hand side is transformed with a FFT and an independent GMRES is solved for each diagonal block of the block-diagonalized matrix, instead of a single GMRES using the matrix-vector product of the block circulant matrix.
     The number of iterations differs from previous versions, and the GMRES of each block stops as soon as this block has converged.
     The block-diagonalized matrix is a temporary copy of the size of the compressed matrix, which is now taken into account in the RAM estimation of :class:`~capytaine.bem.engines.DefaultMatrixEngine`. (:pull:`987`)

* **Visualisation**:

   * :meth:`~capytaine.ui.vedo_animations.Animation.add_body` and :meth:`~capytaine.ui.vedo_animations.Animation.add_free_surface` accept new keyword arguments ``color``, ``edge_color`` and ``cmap`` to customize the colors of the animation.
     The ``axes`` parameter of ``vedo.Plotter`` can now be passed to :meth:`~capytaine.ui.vedo_animations.Animation.run` and :meth:`~capytaine.ui.vedo_animations.Animation.save` (e.g. ``axes=0`` to hide the axes). (:pull:`989`)

* **Naming**:

   * The argument ``bodies`` of :meth:`~capytaine.bem.solver.BEMSolver.fill_dataset` is renamed ``body``, since only a single body is accepted since version 3.0. The former name is still accepted as a keyword argument, with a deprecation warning.
     The argument ``pb`` of the functions of :mod:`capytaine.bem.airy_waves` is renamed ``problem``.
     See the new page :doc:`developer_manual/naming_conventions`.


Bug fixes
~~~~~~~~~

* Fix computation of hydrostatic stiffness on multibodies treated as generalized dofs as in previous version. (:pull:`936`)

* For a mesh without waterline (e.g. a fully submerged body), ``edges_waterline`` and ``faces_waterline`` are now empty 2D arrays (of shape ``(0, 2)`` and ``(0, 4)``) instead of 1D arrays, so that the computations on the waterline do not fail. (:pull:`968`)

* Fix a memory leak when solving with a mesh having two nested symmetries (two reflection planes or a dihedral symmetry): the influence matrices of all the previously solved frequencies were kept in memory. (:pull:`977`)

* The GDF reader of :func:`~capytaine.meshes.io.load_mesh` now follows the free format of WAMIT: the coordinates of a panel can be spread over any number of lines, extra tokens after them (e.g. a panel number) and lines after the ``NPAN`` panels (e.g. ``NPAND``) are ignored, and commas and ``D`` exponents are accepted.
  A warning is emitted for the dipole panels of the WAMIT Version 6 format, which are not supported, and an error is raised for walls (negative ``ISX`` or ``ISY``) and higher-order geometries (``IGDEF`` other than 0). (:pull:`978`)

* Fix :meth:`~capytaine.meshes.meshes.Mesh.extract_faces` on a mesh with faces metadata, that was failing. It now also accepts a slice or a boolean mask to select the faces. (:pull:`979`)

* Fix the build from source on Linux aarch64, where GCC has no libquadmath: only link it on Windows. (:pull:`986`)

* Fix a stutter in the looping animations of :class:`~capytaine.ui.vedo_animations.Animation`: the last frame was identical to the first one. (:pull:`989`)

* The self-influence term of the double layer operators is now added wherever a collocation point lies on a face of the source mesh instead of on the diagonal of the matrix. (:pull:`983`)

   * In particular, velocities on the hull computed at an array of points or on a sub-mesh are now the limit on the fluid side, as they already were when passing the mesh itself.

   * The term was also missing when computing the value at field points without a free surface. (:pull:`951`)

   * Faces on the sea bottom (with the default finite depth Green function) now get the coefficient 1, like faces on the free surface, instead of 1/2.

   * A lid slightly below the free surface (closer than ``5e-5`` times the radius of its faces) now also gets the coefficient 1 instead of 1/2, such that the coefficient varies continuously with the depth of the lid.

   * Faces on the free surface are not supported by the legacy finite depth method (``finite_depth_method="legacy"``): they now get the coefficient 1/2 instead of 1.

   * Non-planar quadrilateral faces (which are not officially supported) now get a coefficient slightly different from 1/2, consistent with the limit from the side of the normal.

   * For faces on the free surface (such as lids), the self-influence of the wave part is only computed at the center of the face: the velocity cannot be reconstructed at other points of these faces (see :doc:`user_manual/post_pro`).

* At infinite frequency, ``Delhommeau(finite_depth_method="legacy", gf_singularities="high_freq")`` now uses the high_freq variant of the Green function, as the other settings do, instead of the low_freq one, which was giving wrong results at this frequency.
  Unsupported combinations of frequency and ``gf_singularities`` now raise a ``NotImplementedError`` instead of returning wrong results. (:pull:`983`)

* Fix wrong inertia matrix for non-neutrally buoyant bodies (when ``mass`` is manually specified by the user) (:issue:`992`, :pull:`994`).

* :meth:`~capytaine.meshes.abstract_meshes.AbstractMesh.immersed_part` ignored its ``free_surface`` argument and always clipped the mesh at :math:`z=0`. (:pull:`1001`)

* ``Multibody``.:meth:`~capytaine.bodies.multibodies.Multibody.immersed_part` ignored all its arguments (``free_surface``, ``water_depth``, ``name``): they are now forwarded to the component bodies. (:pull:`1001`)

* ``Multibody.``:meth:`~capytaine.bodies.multibodies.Multibody.compute_rigid_body_inertia` now takes ``rho`` as a keyword-only argument,
  as ``FloatingBody.``:meth:`~capytaine.bodies.bodies.FloatingBody.compute_rigid_body_inertia` does (passing it as a positional argument is deprecated).
  Its ``output_type`` argument is accepted but only ``"body_dofs"`` is supported for a Multibody. (:pull:`1001`)

Internals
~~~~~~~~~

* Add a :code:`pressure_on_hull` attribute to
  :class:`~capytaine.bem.problems_and_results.LinearPotentialFlowResult`, equal
  to :code:`pressure` restricted to the faces of the hull mesh, excluding the
  lid used to remove irregular frequencies (if any). (:pull:`945`)

* Fix the hash of Green functions, which depended on the identity of the object instead of on its settings: two identical Green functions now have the same hash. The string representation (``__str__``, ``__repr__``) and the hash of Green functions are now implemented once in :class:`~capytaine.green_functions.abstract_green_function.AbstractGreenFunction`, driven by ``exportable_settings`` and a ``_default_parameters`` class attribute. (:pull:`953`)

* **Generic matrix backend**:

   * Add the dependency `array-api-compat <https://data-apis.org/array-api-compat/>`_ (and `array-api-strict <https://github.com/data-apis/array-api-strict>`_ to the test dependencies).
     The new module :mod:`capytaine.tools.array_backend` provides helpers (``is_array``, ``complex_dtype``, ``as_complex``, ``to_backend_of``, ``to_numpy``) to write code that works with any array library implementing the array API standard. (:pull:`956`)

   * The :class:`~capytaine.bem.solver.BEMSolver` and the :class:`~capytaine.bem.engines.DefaultMatrixEngine` can now work with a Green function returning matrices from another array library than NumPy, as long as it implements the array API standard (using ``array-api-compat``) and an LU decomposition has been registered with :func:`~capytaine.bem.linear_solvers.lu_decompose`. (:pull:`957`)
     The results and the post-processing stay NumPy arrays.
     The subclasses of :class:`~capytaine.bem.linear_solvers.AbstractLUDecomposedMatrix` now have to define the method ``__array_namespace__`` and the attribute ``device``, as arrays of the array API standard do.
     The Green functions have new attributes ``matrices_array_backend`` and ``matrices_device`` to declare the array library and the device of their matrices (NumPy and ``"cpu"`` by default).
     The ``gmres`` linear solver raises ``NotImplementedError`` for matrices that are not NumPy arrays.
     Meshes with symmetries are supported: the block matrices of :mod:`capytaine.tools.block_circulant_matrices` are now implemented with the array API standard instead of NumPy.
     Meanwhile, fix the conversion of a :class:`~capytaine.tools.block_circulant_matrices.BlockDiagonalMatrix` to a NumPy array, that was raising an ``AttributeError``. (:pull:`958`)
     Block matrices can now be built from an array of shape ``(nb_blocks, n, m)`` or a list of blocks.
     The blocks of a :class:`~capytaine.tools.block_circulant_matrices.BlockCirculantMatrix` have to be arrays and not other block matrices anymore (use :class:`~capytaine.tools.block_circulant_matrices.NestedBlockCirculantMatrix` instead).

   * Methods about LU decomposition of numpy arrays have moved from :mod:`~capytaine.tools.block_circulant_matrices` to the new module :mod:`~capytaine.bem.linear_solvers`, and the GMRES solver has moved from :mod:`~capytaine.bem.engines` to the same module as :func:`~capytaine.bem.linear_solvers.solve_gmres`.
     :func:`~capytaine.bem.linear_solvers.lu_decompose` and :func:`~capytaine.bem.linear_solvers.solve_gmres` are now :func:`functools.singledispatch` functions,
     and the LU decompositions are subclasses of the new abstract class :class:`~capytaine.bem.linear_solvers.AbstractLUDecomposedMatrix`.
     The LU decomposition or GMRES solve of a new type of matrices can be supported by the linear solver of the :class:`~capytaine.bem.engines.DefaultMatrixEngine` by registering it with ``lu_decompose.register`` and ``solve_gmres.register``. (:pull:`954`, :pull:`987`)


* Speed up the test suite by about a factor of 2, by running it with
  ``OMP_NUM_THREADS=1`` (multithreading is mostly overhead on the small meshes of
  the tests) and by sharing the Green function instances between tests (instead
  of reloading the tabulation at each test). Helpers shared by several test
  files are gathered in ``pytest/capytaine_test_helpers.py``. (:pull:`960`)

* **Rework the dof module**:

  * The rest of the code now only evaluates dofs on meshes.
    :meth:`~capytaine.bodies.dofs.AbstractDof.evaluate_motion` and
    :meth:`~capytaine.bodies.dofs.AbstractDof.evaluate_gradient_of_motion`
    take an optional argument ``location`` (``"faces_centers"`` by default,
    ``"quadrature_points"`` or ``"waterline"``).
    ``evaluate_motion_at_points`` and ``evaluate_gradient_of_motion_at_points`` are now considered
    the low-level definition of the dofs, to be implemented by most subclasses of
    :class:`~capytaine.bodies.dofs.AbstractDof`, except when reference to the mesh is required
    like for :class:`~capytaine.bodies.dofs.DofOnSubmesh`.
    User implemented subclasses of ``AbstractDof`` needs no change. (:pull:`969`)

  * The implementations of :meth:`~capytaine.bodies.dofs.AbstractDof.evaluate_motion_at_points` and
    :meth:`~capytaine.bodies.dofs.AbstractDof.evaluate_gradient_of_motion_at_points`
    accept arrays of points of shape ``(..., 3)`` instead of only ``(nb_points, 3)``. (:pull:`969`)

  * Remove the ``evaluate_motion_at_points`` and ``evaluate_gradient_of_motion_at_points``
    methods of :class:`~capytaine.bodies.dofs.DofOnSubmesh` which
    were indexing arbitrary points as if they were mesh faces. (:pull:`938`, :pull:`969`)

  * :class:`~capytaine.bodies.dofs.DofOnSubmesh` now only accepts a boolean array of size
    ``nb_faces`` to define its faces (not anymore a list of indices or a slice). (:pull:`969`)

  * Add :meth:`~capytaine.bodies.dofs.AbstractDof.evaluate_second_order_motion` to the dofs,
    returning the second-order term of the expansion of the motion with respect to the amplitude of a pair of dofs.
    It is zero except for pairs of rotations around the same center, for which it follows the roll-pitch-yaw
    sequence of rotations of WAMIT (``R = R_roll R_pitch R_yaw``).
    Also add :meth:`~capytaine.bodies.dofs.AbstractDof.evaluate_gradient_of_second_order_motion`
    returning the gradient of the second-order motion.
    They take a location argument like the first order ones.
    For :class:`~capytaine.bodies.dofs.DofOnSubmesh`, it is zero outside of the faces common to both dofs
    (e.g. for two rotations of two different bodies of a multibody). (:pull:`961`)

* **Tooling for mean drift force**:

   * Add :class:`~capytaine.tools.perturbation_expansion.PerturbationExpansion` to
     compute product of first and second order expansions, for the second-order
     forces. It supports batched fields (e.g. one matrix per face), accepts plain
     arrays and scalars as order-0 operands, and provides ``trace``, ``sum``,
     ``expand_dims``, ``squeeze``, ``det`` and ``inv``.
     Its subclass :class:`~capytaine.tools.perturbation_expansion.DifferenceFrequencyExpansion`
     holds complex amplitudes for several wave components at once, and computes the full
     difference-frequency QTF of an expression in one evaluation.
     First-order quantities are built with :meth:`~capytaine.tools.perturbation_expansion.DifferenceFrequencyExpansion.first_order`.
     :func:`~capytaine.post_pro.mean_drift_force.compute_near_field_mean_drift_force` is now computed with :class:`~capytaine.tools.perturbation_expansion.DifferenceFrequencyExpansion`,
     from the unexpanded integral of the pressure on the moving body, for any dofs
     with a gradient of motion, with the help of
     :meth:`~capytaine.bodies.bodies.FloatingBody.integrate_pressure_on_moving_body`
     and
     :meth:`~capytaine.bodies.bodies.FloatingBody.integrate_pressure_on_waterline`.
     Add the properties ``waterline_edges_centers``, ``waterline_edges_normals`` and ``waterline_faces_indices`` to the meshes. (:pull:`962`)

   * Add the private methods ``BEMSolver._compute_potential_from_sources`` and ``BEMSolver._compute_potential_gradient_from_sources``, evaluating the potential or its gradient from bare source distributions (given with the mesh and the Green function parameters, without a result object).
     The sources can have leading batch axes, in which case the influence matrix is built only once and multiplied by all the source distributions at once.
     :meth:`~capytaine.bem.solver.BEMSolver.compute_potential`, :meth:`~capytaine.bem.solver.BEMSolver.compute_velocity`, :meth:`~capytaine.bem.solver.BEMSolver.compute_pressure` and :meth:`~capytaine.bem.solver.BEMSolver.compute_free_surface_elevation` are now thin wrappers around them.
     The ``LazyMatrix`` class now supports products with a 2D right-hand side. (:pull:`965`)

* **Rework of the diagonal term in double layer operators**:

   * The self-influence term of the double layer operators is computed in the Fortran core as the one-sided limit of the integral of the Rankine term (and of its reflections) over the faces, wherever a collocation point lies on a face.
     The Fortran subroutine ``add_diagonal_term`` has been removed. (:pull:`983`)

   * **Breaking (for custom Green function implementations)** The ``diagonal_term_in_double_layer`` parameter of the ``evaluate`` methods of the Green functions (and of the matrix engine) has been removed: the self-influence term is always included.
     Custom Green functions should include the self-influence term in their double layer operators, since the engine does not ask for it anymore.
     For a mesh evaluated on itself with planar faces, the principal value can be recovered by subtracting 1/2 from the diagonal (1 for faces on the free surface or on the sea bottom). (:pull:`983`)


-------------------------------
New in version 3.0 (2026-08-21)
-------------------------------

Version 3 includes a major rewrite of several internal modules, most notably
the ``meshes`` module which has been rewritten from scratch.

About the new mesh module
~~~~~~~~~~~~~~~~~~~~~~~~~

* **No in-place mutation of the mesh objects.**
  To make the maintenance of the mesh routines easier, all in-place transformation of the objects have been removed.
  Code such as the following::

    mesh = cpt.load_mesh("...")
    mesh.translate_x(1.0)
    mesh.keep_immersed_part()
    mesh.show()  # Show translated and clipped mesh

  can be rewritted as::

    mesh = cpt.load_mesh("...")
    mesh = mesh.translated_x(1.0)
    mesh = mesh.immersed_part()
    mesh.show()

  or more consisely::

    mesh = cpt.load_mesh("...").translated_x(1.0).immersed_part()
    mesh.show()

  In the latter version, each method call returns a new Python object of class ``Mesh`` which is the object now referred to by the variable name ``mesh``.
  The new version makes it less error prone to have complex workflows such as::

    full_mesh = cpt.load_mesh("...")
    full_mesh_draft = full_mesh.vertices[:, 2].min()
    for draft in [1.0, 2.0, 3.0]:
        mesh = full_mesh.translated_z(full_mesh_draft - draft).immersed_part()
    ...

  without any risk to overwriting the original ``full_mesh``.

  The only usage of in-place transformations is for performance critical part of the code.
  Given that most hydrodynamical meshes are usually below 100k faces, Capytaine's mesh class is usually not the performance bottleneck.
  Computation intensive mesh transformations should be done with a dedicated meshing tool and not directly in Capytaine anyway.
  If you find yourself nonetheless struggling with performance issues of the new mesh module in Capytaine, please open an issue on Github.

* **No in-place mutation of the body objects.**
  For the same reasons as above, the in-place transformations of the ``FloatingBody`` object have been removed.

  Code such as the following::

    body = cpt.FloatingBody(mesh=mesh)
    body.rotation_center = (0, 0, -1)
    body.add_all_rigid_body_dofs()
    body.keep_only_dofs(['Heave'])
    body.keep_immersed_part()
    body.translate([0, 1, 0])

  can be rewritten as::

    body = cpt.FloatingBody(
      mesh=mesh,
      dofs=cpt.rigid_body_dofs(rotation_center=(0, 0, -1), only=["Heave"])
    )
    body = body.immersed_part()
    body = body.translated([0, 1, 0])

* **Only a few built-in mesh loaders, but transparently use external libraries**
  Only the domain mesh file formats (Nemoh's, WAMIT's, Hydrostar's and HAMS's) are built-in in Capytaine.
  Loading a mesh in a general purpose file format such as GMSH or STL is still easy, assuming a third party library supporting this file format is installed (see :doc:`user_manual/mesh`).

* **No more mesh writers**
  To reduce the burden of maintenance, mesh writers have been removed.
  The mesh objects can be exported to external libraries that can write mesh files.
  As a consequence ``export_as_Nemoh_directory`` has been moved out of Capytaine.

* **Symmetries are only available around the main axis.**
  The ``Plane`` and ``Axis`` objects have been removed.
  Symmetric meshes using ``ReflectionSymmetricMesh`` can now only be defined for global symmetries across the ``'xOz'`` and ``'yOz'`` planes.
  Other planes and local symmetries used to be supported in the previous version of Capytaine, but they were making the implementation much more complicated for little practical gain, so it has been chosen for this new version to reduce the scope but make sure that this feature is well integrated with all the other features of Capytaine
  Similarly, transformations with the ``mirrored`` and ``rotated`` methods don't work with arbitrary plane or axis anymore.
  Most transformation can still be performed by combining translation, rotation and mirroring.
  More complex transformations should be done in a dedicated meshing software.

* Consequently to the removal of ``Plane`` and ``Axis``, the methods
  ``Mesh.clipped`` and ``FloatingBody.clipped`` don't take as argument a
  ``Plane`` object, but directly a point and a normal (as two 3-ple of floats).

* **Rotation symmetric meshes have been completely reworked.**
  They are now well integrated with other features such as irregular frequencies removal.
  The user interface has been changed since the experimental methods from previous versions.
  See :class:`~capytaine.meshes.symmetric_meshes.RotationSymmetricMesh`.
  The method to create a symmetric mesh from a profile of points has also changed, see :meth:`~capytaine.meshes.symmetric_meshes.RotationSymmetricMesh.from_profile_points`.
  Also the dihedral symmetry (nested reflection symmetry within a rotation symmetry) is now supported.

* **Prototype translation symmetry has been removed.**
  As a consequence, the ``translation_symmetry`` arguments of the mesh generations functions has been removed.

* Mesh quality checks have been reworked.

* If no name is provided, no generic name is given to the mesh, no name is used.
  Meshes' names are only useful to keep track of Python objects, since printing the full list of points and faces is not very convenient.

* Default 3D display now uses `pyvista <https://docs.pyvista.org/>`_ as a backend instead of raw ``vtk``. Please consider installing ``pyvista``.
  The ``matplotlib`` backend is also still available for static mesh viewing.
  Some keyword argument might have been changed to uniformize usage of the two 3D backends.
  Former animation tooling has been replaced with new tools using the `vedo <https://vedo.embl.es/>`_ library as a backend.
  They can be found in :mod:`~capytaine.ui.vedo_animations` with examples of usage in the cookbook.

* The barely-used and barely-documented ``geometric_center`` attribute of the mesh and the bodies have been removed.

* Support for optionally using quadratures from Quadpy has been removed.

Other major changes
~~~~~~~~~~~~~~~~~~~

* Add :class:`~capytaine.bodies.multibodies.Multibody` meant to represent a
  **multibody system**. For hydrodynamics, this is equivalent to the previous
  behavior of coalescing bodies together. For hydrostatics, the new class
  is slightly more powerful, for instance by being able to keep track of
  several center of buoyancy and center of mass. (:pull:`822`)

  Joining bodies with :meth:`~capytaine.bodies.bodies.FloatingBody.join_bodies`
  or ``+`` now creates a :class:`~capytaine.bodies.multibodies.Multibody` instance. It can be converted back to a
  :class:`~capytaine.bodies.bodies.FloatingBody` instance with::

    both = body_1 + body_2  # `both` is now a Multibody
    both = (body_1 + body_2).as_FloatingBody  # Recover former behavior of joining FloatingBody with a FloatingBody

  :class:`~capytaine.bodies.bodies.FloatingBody` and
  :class:`~capytaine.bodies.multibodies.Multibody` both inherits from the
  abstract class :class:`~capytaine.bodies.abstract_bodies.AbstractBody`
  (:pull:`873`)


* **Hydrostatics (including multibody hydrostatics) are now stored in an xarray Dataset**.
   The main way to get hydrostatics properties about a ``FloatingBody`` or a
   new ``Multibody`` is through :func:`~capytaine.compute_hydrostatics_dataset`.
   This function is called automatically by default when using
   :meth:`~capytaine.bem.solver.BEMSolver.fill_dataset`, such that hydrostatics
   data should always be found near hydrodynamics data in datasets outputted by
   Capytaine.
   The new data stored by default in the output dataset include notably the definition
   of the ``rotation_center`` of the bodies.
   For multibody cases, the dataset contains a new `body` dimension to store
   the rotation center, the center of mass and the center of buoyancy of each
   body individually (other magnitudes such as hydrostatic stiffness, inertia
   matrix, added mass, radiation damping and excitation forces are still stored
   using the ``radiating_dof`` and ``influenced_dof`` dimensions which may
   contains body names, but cannot be stored body-by-body in the ``body``
   dimension).
   (:pull:`887`)
   The xarray hydrostatics dataset can be expoted to Nemoh format with the new
   :func:`~capytaine.io.legacy.export_hydrostatics_from_dataset`, which is called automatically by :func:`~capytaine.io.xarray.export_dataset` when choosing Nemoh's format. (:pull:`898`)


* **New internal data model for rigid body dofs** with the classes
  :class:`~capytaine.bodies.dofs.TranslationDof` and
  :class:`~capytaine.bodies.dofs.RotationDof`. (:pull:`838`)
  This should ensure that rigid dofs are detected and treated as such, without
  relying only on their name.
  This is relevant for multiple bodies and articulated bodies when computing:
  * hydrostatics, where the exact hydrostatic stiffness formula for rigid body dofs can be used instead of the approximation for generalized dofs.
  * forward speed, where the m-term is currently only implemented for rigid dofs.

  Subsequently :func:`~capytaine.bodies.dofs.rigid_body_dofs` now instantiates the new dof class instead of a placeholder.
  It now has an additional input argument ``only`` to have only some of the six rigid body dofs.
  Also a rotation center should be passed, because the properties of the body
  (e.g. `center_of_mass`) cannot be accessed at that stage. (:pull:`838`)


* **Far-field mean drift force** evaluation with :func:`~capytaine.post_pro.mean_drift_force.far_field_mean_drift_force`.
  Export of far-field mean drift force to WAMIT `.8` format has also been implemented.

Minor changes
~~~~~~~~~~~~~

* Add option :code:`'lu_decomposition_with_overwrite'` for the :code:`linear_solver` of :class:`~capytaine.bem.engines.DefaultMatrixEngine`, which reduces the RAM usage of the solver (:pull:`775`).

* Velocity in the fluid can be post-processed in the limit frequencies (:math:`\omega = 0` or :math:`\omega = \infty`). Divide it by :math:`\omega` to have a finite value (:pull:`777`).

* Display in the log the RAM usage estimation before a batch resolution and the measured RAM usage at the end of the resolution (:pull:`784`)

* **Breaking** When building the dataset in :meth:`~cpt.bem.solver.fill_dataset`, the previous ``kochin`` attribute has been renamed to ``kochin_radiation``
  to be consistent with the existing ``kochin_diffraction`` attribute.

* **Breaking** Remove the geometric body classes ``cpt.Sphere()``,
  ``cpt.VerticalCylinder()``, ``cpt.HorizontalCylinder()``, ``cpt.Disk()``,
  ``cpt.Rectangle()``, ``cpt.RectangularParallelepiped()``, that were marked as
  deprecated since version 2.0. Consider using instead::

    cpt.FloatingBody(mesh=cpt.mesh_sphere(...), ...)

  or something equivalent, separating the geometric mesh generation from the
  floating body definition.

* Mesh quadrature (if defined) is used for hydrostatics computations.
  Since meshes have no quadrature by default, the default hydrostatics results remain the same.
  Using `mesh.with_quadrature('Gauss-Legendre 2')` can lead to slightly better results,
  although the limitation is often the geometric approximation of the shape by a flat panels mesh.
  (:pull:`847`)

* **Breaking** The deprecated ``FreeSurface`` class and ``BEMSolver.get_potential_on_mesh`` and ``BEMSolver.get_free_surface_elevation`` methods have been removed.
  They can be replaced by just any mesh representation of the free surface and the methods :meth:`~capytaine.bem.solver.BEMSolver.compute_potential` and :meth:`~capytaine.bem.solvr.BEMSolver.compute_free_surface_elevation`.

* Computing the pressure or free surface elevation in post-processing does not
  allocate a very large matrix for a single matrix-vector product, but instead
  allocate and evaluate only a few rows of the matrix at a time (:pull:`860`).

* Warn the user if the ``water_depth`` would be better set to infinity than to a very large number (:pull:`880`).

* **Breaking** Remove the `body_name` dimension from output dataset, and the possibility to automatically stack together outputs for different "bodies" (that is geometries) in the same dataset.
  Now :func:`~capytaine.io.xarray.problems_from_dataset` and :meth:`~capytaine.bem.solver.fill_dataset` can only take a single body as input (or a list with a single element for backward compatibility).
  This decision is meant to make it easier to output multibody hydrostatics (see above), meshes data and local pressures in the output dataset. (:pull:`885`)

Bug fixes
~~~~~~~~~

* Fix type of the right-hand-side of the linear solver when using option :code:`floating_point_precision = 'float32'` in :class:`~capytaine.green_functions.delhommeau.Delhommeau`.
  As a consequence, the whole computation is done in single precision and the RAM usage is lower as expected. (:pull:`774`)

* Fix the timer for parallel resolution, i.e. when :code:`n_jobs` is greater than 1. Now the durations for each process are displayed. (:pull:`782`)

* Hydrostatics methods better take into account the free surface even when
  the mesh has not been clipped yet.
  Internally, the mesh is clipped before computing methods such as
  :meth:`~cpt.bodies.bodies.FloatingBody.disp_volume` or
  :meth:`~cpt.bodies.bodies.FloatingBody.center_of_buoyancy`, such that the
  computed displaced volume is always actually the volume below :math:`z=0` and the
  center of buoyancy is always below the free surface.
  The inertia matrix always uses the displaced water mass for the mass and
  compute the inertia moments on the full shape if the full mesh is provided.
  (:pull:`794`)

* Fix the frequency type in the dimensions of the dataset returned by :meth:`~cpt.io.xarray.kochin_data_array`. Previously, the dimension was always named ``omega``;
  it is now named ``omega``, ``freq``, ``period``,  ``wavenumber`` or ``wavelength`` depending on the user settings.

* Fix a bug when computing the Kochin function on a mesh with a lid. The Kochin function now also takes the faces on the lid into account. (:issue:`833`)

* Fix WAMIT output in ``.1`` file where 0 and infinite frequency added mass where interverted. (:pull:`855`)

* Fix resolution warning message to include ``lid_mesh`` (:issue:`867` and :pull:`868`)

* Progress bar display progress of groups of problems solved, not single problems, leading to more accurate time estimation (:pull:`882`)

* The RAO used to be computed wrongly with the transpose of the actual transfer function. (:issue:`891` and :pull:`892`)

* :func:`~capytaine.io.xarray.assemble_matrices` now returns the matrices ordered along the frequency axis like the input ``results``, instead of sorted by increasing frequency. (:issue:`797`)

* Exporting to Nemoh's ``Hydrostatics.dat`` stores the displaced volume, not the total volume of the body.

* The logging is not forcefully overridden by Capytaine on import. Capytaine
  logging's setting are only set if no logging has been set before.
  (:pull:`922`)

Internals
~~~~~~~~~

* **Breaking** The ``green_function`` is not an attribute of the :class:`~capytaine.bem.solver.BEMSolver` anymore, but of the engine.
  The motivation is that not all engines can be made compatible with all Green function implementations (although the builtins one are).
  The possibility to call ``BEMSolver(green_function=...)`` is kept as a convenient shortcut to ``BEMSolver(engine=DefaultMatrixEngine(green_function=...))``.
  Calls to ``BEMSolver(green_function=..., engine=...)`` now raise an error. (:pull:`752`)
  Post-processing new requires the implementation of the methods ``build_S_matrix`` and ``build_fullK_matrix`` by the engine (:pull:`753`)

* New implementation of the block symmetric matrices for mesh symmetry, now
  used by :class:`~capytaine.bem.engines.DefaultMatrixEngine` (:pull:`754`).

* Rafactor of the :class:`~capytaine.bem.engines.DefaultMatrixEngine` to make the
  caching more straightforward and improve its interaction with LU
  decomposition and symmetries. (:pull:`755`)

* The whole ``matrices`` module as well as the corresponding engines in
  ``bem/engines.py`` and ``tool/lru_caches.py`` have been removed from
  Capytaine. For compatibility, they will remain accessible from a separate
  package. (:pull:`757`, :pull:`765`)

* The new ``Mesh`` class has a ``faces_metadata`` attribute storing fields
  defined on each faces of the mesh. When faces are added or removed, the
  metadata are automatically updated accordingly. (:pull:`791`)

* Move hydrostatics routines in a dedicated module and rewrite corresponding tests (:pull:`794`)
  Change behavior of hydrostatic stiffness when no dof is defined: return an empty matrix rather than raising an error, in order to better fit in multibody cases (:pull:`883`).

* Refactor the implementation of the timer to make it easier to include more steps (:pull:`809`)

* Parameters ``free_surface``, ``water_depth`` and ``wavenumber`` are always
  keyword arguments in the engine and the Green function (:pull:`812`)

* **Breaking** :meth:`~capytaine.bodies.FloatingBody.add_rotation_dof` takes
  arguments called ``rotation_center`` and ``direction`` instead of an ``Axis``
  object. Also the geometric center is not used anymore as a fallback value for
  ``rotation_center``.

* The S matrix can now be computed even if the K matrix is not defined,
  for example when evaluating the :meth:`~capytaine.bem.solver.compute_free_surface_elevation` along the waterline.

* New function implemented :func:`~capytaine.meshes.waterline_integral` to compute the integral of a function along the water line of a mesh.

* **Breaking** "Full double-layer matrices" are now stored as array of shape (3, n, m)
  (or 3 matrices of shape (n, m)) instead of (n, m, 3) (:pull:`869`).
