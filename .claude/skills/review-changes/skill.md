---
name: Review Changes
description: Perform a structured code review using change detection and impact
---

## Review Changes

Review the change with the knowledge graph, focusing on risk.

### Steps

1. Run `detect_changes` to get risk-scored change analysis.
2. Run `get_affected_flows` to find impacted execution paths.
3. For each high-risk function, run `query_graph` with pattern="tests_for" to check test coverage.
4. Run `get_impact_radius` to understand the blast radius.
5. For any untested changes, suggest specific test cases.

### Output Format

Provide findings grouped by risk level (high/medium/low) with:
- What changed and why it matters
- Test coverage status
- Suggested improvements
- Overall merge recommendation

## Token Efficiency
Start with `get_minimal_context(task="<your task>")` for a cheap overview. Keep `detail_level="minimal"` until it stops being enough, then use "standard". Spend as many graph calls as the task needs.
