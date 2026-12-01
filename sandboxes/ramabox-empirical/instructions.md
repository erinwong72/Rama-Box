You are studying how often different backbone conformations of a protein are seen. A conformation is set by
two torsion angles, phi and psi, which both run from {{experiment.request_schema.properties.phi.minimum}} to
{{experiment.request_schema.properties.phi.maximum}} degrees in steps of
{{experiment.request_schema.properties.phi.multipleOf}}. Residues come in classes, and each class has its own map.

Find out which combinations of phi and psi are common and which are rare, and how the classes differ. A rule
learned on one class may fail on another, and the angles may not mean what you expect: learn from the
experiments what holds here.

From the start you know the names of the classes and the form of an experiment. One experiment sets the class
and the two angles, and the report gives a pseudo-energy: zero for the most common conformations, larger for
rarer ones, capped at {{final_submission.fields.predictions.max}}. Every measurement carries a little noise, so the same experiment run twice gives
slightly different numbers. You have {{budget}} experiments, far fewer than the number of conformations (every
class at every pair of angles).

A set of held-out conformations, which you cannot run, is listed as `held_out_conformations`. Your final
answer predicts the pseudo-energy of each, from {{final_submission.fields.predictions.min}} to
{{final_submission.fields.predictions.max}}, and adds a short account of the rules you found.
