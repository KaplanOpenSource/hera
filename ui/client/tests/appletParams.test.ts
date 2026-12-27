// @vitest-environment node
import { describe, it, expect } from 'vitest';
import {
  descWithParamValue,
  isLockedValue,
  paramLeavesOf,
  parametersNodeNames,
} from '../src/components/applet/appletParams';
import { WorkflowBlock, WorkflowDesc } from '../src/shared/types';

const paramsNode = (params: { [key: string]: any }) => {
  return { type: 'general.Parameters', Execution: { input_parameters: params } };
};

const makeBlock = (): WorkflowBlock => {
  return {
    nodeList: ['Second', 'run', 'First'],
    nodes: {
      First: paramsNode({ name: 'a' }),
      run: { type: 'general.RunOsCommand', Execution: { input_parameters: { Command: 'ls' } } },
      Second: paramsNode({ count: 3, mesh: { cells: [10, 20], fine: true } }),
    },
  };
};

describe('parametersNodeNames', () => {
  it('is empty when there is no block', () => {
    expect(parametersNodeNames(undefined)).toEqual([]);
  });

  it('is empty when no node is a Parameters node', () => {
    const block = { nodeList: ['run'], nodes: { run: { type: 'general.RunOsCommand' } } };
    expect(parametersNodeNames(block)).toEqual([]);
  });

  it('lists the Parameters nodes in nodeList order', () => {
    expect(parametersNodeNames(makeBlock())).toEqual(['Second', 'First']);
  });

  it('falls back to the keys of nodes when there is no nodeList', () => {
    const { nodeList: _drop, ...block } = makeBlock();
    expect(parametersNodeNames(block)).toEqual(['First', 'Second']);
  });

  it('skips a name in nodeList that has no node', () => {
    expect(parametersNodeNames({ nodeList: ['gone'], nodes: {} })).toEqual([]);
  });
});

describe('isLockedValue', () => {
  it('locks text that holds a reference', () => {
    expect(isLockedValue('{#moduleName}')).toBe(true);
    expect(isLockedValue('{Parameters.output.x}')).toBe(true);
    expect(isLockedValue('cases/{Parameters.output.x}/run')).toBe(true);
  });

  it('does not lock plain text', () => {
    expect(isLockedValue('room.obj')).toBe(false);
    expect(isLockedValue('')).toBe(false);
  });

  it('does not lock values that are not text', () => {
    expect(isLockedValue(64)).toBe(false);
    expect(isLockedValue(true)).toBe(false);
    expect(isLockedValue(null)).toBe(false);
    expect(isLockedValue({ a: '{x}' })).toBe(false);
  });
});

describe('paramLeavesOf', () => {
  it('is empty for no parameters', () => {
    expect(paramLeavesOf({})).toEqual([]);
  });

  it('lists the values in stored order with readable labels', () => {
    expect(paramLeavesOf({ OFversion: 'of10', decomposeProcessors: 64, steady: false, extra: null })).toEqual([
      { path: 'OFversion', label: 'O Fversion', value: 'of10' },
      { path: 'decomposeProcessors', label: 'Decompose Processors', value: 64 },
      { path: 'steady', label: 'Steady', value: false },
      { path: 'extra', label: 'Extra', value: null },
    ]);
  });

  it('walks nested objects and lists down to the single values', () => {
    expect(paramLeavesOf({ mesh: { cells: [10, 20], fine: true }, items: [{ k: 'v' }] })).toEqual([
      { path: 'mesh.cells.0', label: 'Mesh / Cells / 0', value: 10 },
      { path: 'mesh.cells.1', label: 'Mesh / Cells / 1', value: 20 },
      { path: 'mesh.fine', label: 'Mesh / Fine', value: true },
      { path: 'items.0.k', label: 'Items / 0 / K', value: 'v' },
    ]);
  });

  it('shows nothing for an empty object or list', () => {
    expect(paramLeavesOf({ none: {}, empty: [] })).toEqual([]);
  });
});

describe('descWithParamValue', () => {
  it('sets a value when the block is at the top level', () => {
    const desc: WorkflowDesc = { workflowName: 'wf', workflow: makeBlock() };
    const updated = descWithParamValue(desc, 'First', 'name', 'b');
    const block = updated.workflow as WorkflowBlock;
    expect(block.nodes!.First.Execution!.input_parameters).toEqual({ name: 'b' });
    expect(block.nodeList).toEqual(['Second', 'run', 'First']);
    expect(updated.workflowName).toBe('wf');
  });

  it('sets a value when the block is wrapped in { workflow }', () => {
    const desc: WorkflowDesc = { workflow: { workflow: makeBlock() } };
    const updated = descWithParamValue(desc, 'First', 'name', 'b');
    const wrapped = updated.workflow as { workflow: WorkflowBlock };
    expect(Object.keys(wrapped)).toEqual(['workflow']);
    expect(wrapped.workflow.nodes!.First.Execution!.input_parameters).toEqual({ name: 'b' });
  });

  it('sets a nested value and keeps its siblings', () => {
    const desc: WorkflowDesc = { workflow: makeBlock() };
    const updated = descWithParamValue(desc, 'Second', 'mesh.cells.1', 99);
    const block = updated.workflow as WorkflowBlock;
    expect(block.nodes!.Second.Execution!.input_parameters)
      .toEqual({ count: 3, mesh: { cells: [10, 99], fine: true } });
  });

  it('leaves the other nodes and the node type as they were', () => {
    const desc: WorkflowDesc = { workflow: makeBlock() };
    const updated = descWithParamValue(desc, 'First', 'name', 'b');
    const block = updated.workflow as WorkflowBlock;
    expect(block.nodes!.First.type).toBe('general.Parameters');
    expect(block.nodes!.run).toEqual(makeBlock().nodes!.run);
    expect(block.nodes!.Second).toEqual(makeBlock().nodes!.Second);
  });

  it('leaves the original desc untouched', () => {
    const desc: WorkflowDesc = { workflow: makeBlock() };
    descWithParamValue(desc, 'Second', 'mesh.fine', false);
    expect(desc).toEqual({ workflow: makeBlock() });
  });

  it('re-syncs desc.parameters', () => {
    const desc: WorkflowDesc = { workflow: makeBlock(), parameters: { stale: {} } };
    const updated = descWithParamValue(desc, 'Second', 'count', 4);
    expect(updated.parameters).toEqual({
      Second: { count: 4, mesh: { cells: [10, 20], fine: true } },
      run: { Command: 'ls' },
      First: { name: 'a' },
    });
  });

  it('returns the desc as it is when the node is not there', () => {
    const desc: WorkflowDesc = { workflow: makeBlock() };
    expect(descWithParamValue(desc, 'nope', 'name', 'b')).toBe(desc);
  });

  it('returns the desc as it is when there is no workflow', () => {
    const desc: WorkflowDesc = {};
    expect(descWithParamValue(desc, 'First', 'name', 'b')).toBe(desc);
  });
});
