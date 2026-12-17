# Moderated-session protocol

Synthetic study plan by Elliot Cassem. This protocol was not fielded. There are no participants, no recordings, and no quotes. Nothing in this file is a finding.

The quantitative arm estimates whether Variant A changes task success. Segment samples in the simulation are small for assistive tech and low bandwidth, so the intervals are wide. Sessions are how a later study would learn *why* a difference appears, not a second significance test.

## Sample

Eight sessions in each segment: new, returning, assistive tech, low bandwidth. Thirty-two sessions in total.

Assistive-tech recruitment would require people who use a screen reader, voice control, or keyboard only, and who consent to that being the point of the session. Low-bandwidth sessions would run on a throttled connection the moderator controls. New versus returning would be screened from product tenure, not from a self-label alone.

This is a qualitative sample for the range of problems in a task, not a sample for estimating a rate.

## What each person would do

The task is the Variant A prototype in `prototype/index.html`, then the same task on a control flow if one is built later.

1. Choose a first goal: see results, set a reminder, or talk to a person.
2. Complete the one follow-up the choice reveals (progressive disclosure).
3. Confirm or skip, then say whether the task is finished.

A moderator times the task, counts errors (wrong choice, backtrack, repeated attempt, missed button), and records success against a written completion rule: the person reaches the confirmation step with a goal either chosen or explicitly skipped, and can say what will happen next.

After the task, the participant answers the Single Ease Question (1–7) and the System Usability Scale.

Think-aloud is optional for screen-reader users when speech would collide with the reader. In that case the moderator asks what the person expected after each step instead of during it.

## What the session is trying to explain

Tied to the quantitative risks, not to a hoped-for quote:

- Where large targets and plain-language labels remove or create work for assistive tech.
- Where a skip path prevents a dead end, and where it hides a needed step.
- Where low-bandwidth participants wait, mis-tap, or abandon for reasons the success bit cannot separate from the label changes.
- Where a visual refresh (Variant B) would have been enough, if a B prototype is added later.

## Analysis plan, if sessions were run

- Code barriers, recoveries, and wording problems. Keep codes tied to a timestamp and a step.
- Do not compute a success rate from 32 sessions and treat it as the experiment.
- Put codes next to the segment estimates in a joint display: one row per segment, quantitative interval on one side, issue list on the other.
- Quotes, if any were ever collected, would be checked against the recording before they were used. This repository does not contain any.

## Stop rule for the qualitative arm

Stop at eight per segment, or earlier in a segment if two consecutive sessions add no new barrier code. Do not stop because a theme "confirms" the A/B result.
