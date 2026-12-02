#ifndef _ExternalForce_H
#define _ExternalForce_H

#include "PotAccel.H"
#include "Component.H"

//! External force PotAccel members
/*! 
  This does little but make sure that user is not loading a class
  that is not designed to be an external force.
 */
class ExternalForce : public PotAccel
{
  //! Bring in base-class overloads
  using PotAccel::determine_coefficients;

private:

  void determine_coefficients(void);

  void * determine_coefficients_thread(void * arg);

protected:

  /** Called to evaluate acceleration
      Default version calls the provided thread function.
      Can be overloaded to provide additional non-threaded
      tasks.
  */
  virtual void determine_acceleration_and_potential(void);

  /** User info divider
      Make demarcation in output log
  */
  void print_divider(void);

public:

  //! Name of external force (mnemonic)
  string id;
  
  //! Constructor
  /** \param line passes any parameters to the method */
  ExternalForce(const YAML::Node& config);

  //! Destructor
  virtual ~ExternalForce() {}

  //! Will be called by clients to evaluate force
  void get_acceleration_and_potential(Component * compIn);

  /** Multithreaded method (must be thread safe) for force computation
      that must be provided by all derived classes (hence pure virtual) */
  virtual void * determine_acceleration_and_potential_thread(void * arg) = 0;

  //! Finish and clean-up (caching data necessary for restart)
  virtual void finish() {}

  //@{
  /** Optional step-end hook.

      The force evaluation (determine_acceleration_and_potential) runs
      between the drift and the closing velocity kick, where the
      positions are at the new time but the velocities are still half a
      step behind.  A force that needs a synchronized phase space (for
      example, to measure actions or energies) can instead use this
      hook: EXP calls stepEnd() at every synchronized point, that is,
      once after initialization and once at the end of every full step
      (after the closing kick, before the output routines run), but
      only if wantStepEnd(tnow) returns true.  The default is never, so
      existing forces are not affected.

      wantStepEnd() must return the same value on all MPI ranks (e.g.
      decide from tnow only).  stepEnd() is called on all ranks and must
      not change the particles.  On a GPU run, EXP copies the particles
      from the device to the host before calling stepEnd(), but only at
      the times when some force asks for the hook, so a force using it
      needs no CUDA code of its own (and can declare itself cuda aware
      to avoid the per-step copies of the force evaluation).
  */
  virtual bool wantStepEnd(double time) { return false; }
  virtual void stepEnd() {}
  //@}

  // #if HAVE_LIBCUDA==1
#if HAVE_LIBCUDA==1
  //! Copy particles from device for non-cuda forces
  void getParticlesCuda(Component *c);
#endif


};

typedef ExternalForce *maker_t(const YAML::Node&);

#endif

