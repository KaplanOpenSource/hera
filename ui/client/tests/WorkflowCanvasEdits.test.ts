// @vitest-environment node
import { describe, it, expect, vi } from 'vitest';
import { WorkflowCanvasEdits } from '../src/components/workflow/WorkflowCanvasEdits';
import { inputHandleId, nodeInputHandleId, nodeOutputHandleId, outputHandleId } from '../src/components/workflow/workflowDataflow';
import { Reference } from '../src/components/workflow/references/Reference';
import { OUTPUT } from '../src/components/workflow/references/knownKinds';

const nodes = {
  A: { type: 'maker' },
  B: { type: 'plain', Execution: { input_parameters: { cmd: 'run {A.output.result} now', keep: 'as is' } } },
};

const build = () => {
  const callbacks = { onSetNode: vi.fn(), onAddRequire: vi.fn(), onRemoveRequire: vi.fn() };
  return { callbacks, edits: new WorkflowCanvasEdits(['A', 'B'], nodes, callbacks) };
};

// The parameters the last onSetNode call wrote.
const writtenParams = (onSetNode: ReturnType<typeof vi.fn>) => {
  return onSetNode.mock.calls.at(-1)![1].Execution.input_parameters;
};

describe('WorkflowCanvasEdits', () => {
  it('adds a requires link for a node-to-node line', () => {
    const { callbacks, edits } = build();
    edits.connect({ source: 'A', target: 'B', sourceHandle: nodeOutputHandleId('A'), targetHandle: nodeInputHandleId('B') });
    expect(callbacks.onAddRequire).toHaveBeenCalledWith('A', 'B');
  });

  it('writes a reference for an output-to-input line, and requires with it', () => {
    const { callbacks, edits } = build();
    edits.connect({ source: 'A', target: 'B', sourceHandle: outputHandleId('A', 'result'), targetHandle: inputHandleId('B', 'cmd') });
    expect(writtenParams(callbacks.onSetNode).cmd).toContain('{A.output.result}');
    // The same write carries the requires link; a second write would undo the reference.
    expect(callbacks.onSetNode.mock.calls.at(-1)![1].requires).toEqual(['A']);
    expect(callbacks.onAddRequire).not.toHaveBeenCalled();
  });

  it('adds requires when a field is sent to reference an output', () => {
    const { callbacks, edits } = build();
    edits.referenceOutput('B', 'keep', new Reference('A', OUTPUT, 'result'));
    const written = callbacks.onSetNode.mock.calls.at(-1)![1];
    expect(written.Execution.input_parameters.keep).toContain('{A.output.result}');
    expect(written.requires).toEqual(['A']);
  });

  it('ignores a line with no ends', () => {
    const { callbacks, edits } = build();
    edits.connect({ source: null, target: null, sourceHandle: null, targetHandle: null } as any);
    expect(callbacks.onAddRequire).not.toHaveBeenCalled();
    expect(callbacks.onSetNode).not.toHaveBeenCalled();
  });

  it('allows an output-to-input line without the cycle check', () => {
    const { edits } = build();
    expect(edits.canConnect({
      source: 'B',
      target: 'A',
      sourceHandle: outputHandleId('B', 'out'),
      targetHandle: inputHandleId('A', 'p'),
    })).toBe(true);
  });

  it('refuses a dataflow line from a node to itself', () => {
    const { edits } = build();
    expect(edits.canConnect({
      source: 'A',
      target: 'A',
      sourceHandle: outputHandleId('A', 'out'),
      targetHandle: inputHandleId('A', 'p'),
    })).toBe(false);
  });

  it('clears the reference a dataflow line stands for', () => {
    const { callbacks, edits } = build();
    edits.removeDataflowEdge(new Reference('A', OUTPUT, 'result').edgeIdTo('B', 'cmd'));
    expect(writtenParams(callbacks.onSetNode).cmd).not.toContain('{A.output.result}');
  });

  it('removes a requires line by its ends', () => {
    const { callbacks, edits } = build();
    edits.removeEdges([{ id: 'A->B', source: 'A', target: 'B' }]);
    expect(callbacks.onRemoveRequire).toHaveBeenCalledWith('A', 'B');
  });

  it('deletes one field of a node', () => {
    const { callbacks, edits } = build();
    edits.deleteField('B', 'cmd');
    expect(Object.keys(writtenParams(callbacks.onSetNode))).toEqual(['keep']);
  });

  it('inserts a reference at the caret', () => {
    const { callbacks, edits } = build();
    edits.referenceOutput('B', 'keep', new Reference('A', OUTPUT, 'result'), 2);
    expect(writtenParams(callbacks.onSetNode).keep).toBe('as{A.output.result} is');
  });
});
