import { describe, it, expect, vi, afterEach } from 'vitest';
import { cleanup, fireEvent, render, screen } from '@testing-library/react';

// The node renders ReactFlow Handles, which need the ReactFlow store. We only
// care about the editing UI here, so stub them out.
vi.mock('@xyflow/react', () => ({
  Handle: ({ id, children }: { id: string, children?: any }) => <span data-handle-id={id}>{children}</span>,
  NodeResizer: () => null,
  Position: { Left: 'left', Right: 'right', Top: 'top', Bottom: 'bottom' },
  useUpdateNodeInternals: () => () => {},
}));

import { WorkflowFlowNode } from '../src/components/workflow/WorkflowFlowNode';
import { NodeCatalogEntry } from '../src/components/workflow/nodeCatalog';
import { NodeRunStatus } from '../src/components/workflow/nodeRunStatus';
import { keepEmotionCss } from './helpers/emotionCss';

// This file checks the node outlines, so it needs the CSS.
keepEmotionCss();

// The outlined box is the node's own root element.
const nodeBox = (): HTMLElement => {
  return document.querySelector('[data-run-status]') as HTMLElement;
};

// The box that holds the frame: the open editor when it floats, else the node.
const frameBox = (): HTMLElement => {
  return document.querySelector('[data-node-frame]') as HTMLElement;
};

afterEach(() => cleanup());

const catalog: NodeCatalogEntry[] = [
  {
    type: 'openFOAM.constant.g',
    parameters: [
      { name: 'x', is_required: true, source: 'jsonForm' },
      { name: 'y', is_required: true, source: 'jsonForm' },
      { name: 'z', is_required: true, source: 'jsonForm' },
    ],
  },
  { type: 'general.JinjaTransform', parameters: [] },
  { type: 'general.Out', parameters: [], outputs: [{ name: 'result' }, { name: 'log' }] },
];

// The editor only shows while the pointer is on the node, which the canvas
// reports as `expanded`; these tests are about the editor, so it starts open.
const renderNode = (node: any = {}, runStatus?: NodeRunStatus, expanded = true, takeSpace = false, hovered = false) => {
  const onRename = vi.fn();
  const onChange = vi.fn();
  const onIconClick = vi.fn();
  // The canvas passes the top-right icons in; the node only places them.
  const actionButtons = <button aria-label="an icon" onClick={onIconClick} />;
  render(
    <WorkflowFlowNode
      data={{ name: 'node1', node, catalog, onRename, onChange, runStatus, expanded, takeSpace, hovered, actionButtons }}
      selected={false}
      // The rest of NodeProps is unused by the component.
      {...({} as any)}
    />,
  );
  return { onRename, onChange, onIconClick };
};

describe('WorkflowFlowNode', () => {
  it('shows the current name and type', () => {
    renderNode({ type: 'general.JinjaTransform' });
    expect((screen.getByLabelText('node name') as HTMLInputElement).value).toBe('node1');
    expect((screen.getByLabelText('type') as HTMLInputElement).value).toBe('general.JinjaTransform');
  });

  it('updates only the type when the field is typed into', () => {
    const { onChange } = renderNode({ type: '', Execution: { input_parameters: {} } });
    fireEvent.change(screen.getByLabelText('type'), { target: { value: 'custom.type' } });
    expect(onChange).toHaveBeenCalledWith(expect.objectContaining({ type: 'custom.type' }));
    const last = onChange.mock.calls.at(-1)![0];
    expect(last.Execution.input_parameters).toEqual({});
  });

  it('prefills the parameter names when a catalog type is picked', async () => {
    const { onChange } = renderNode({ type: '', Execution: { input_parameters: {} } });
    const input = screen.getByLabelText('type');
    fireEvent.change(input, { target: { value: 'openFOAM.constant.g' } });
    const option = await screen.findByRole('option', { name: /openFOAM\.constant\.g/ });
    fireEvent.click(option);
    const last = onChange.mock.calls.at(-1)![0];
    expect(last.type).toBe('openFOAM.constant.g');
    expect(last.Execution.input_parameters).toEqual({ x: '', y: '', z: '' });
  });

  it('keeps existing parameter values when re-picking a type', async () => {
    const { onChange } = renderNode({ type: '', Execution: { input_parameters: { x: 5 } } });
    const input = screen.getByLabelText('type');
    fireEvent.change(input, { target: { value: 'openFOAM.constant.g' } });
    const option = await screen.findByRole('option', { name: /openFOAM\.constant\.g/ });
    fireEvent.click(option);
    const last = onChange.mock.calls.at(-1)![0];
    expect(last.Execution.input_parameters).toEqual({ x: 5, y: '', z: '' });
  });

  it('renames the node on blur of the name field', () => {
    const { onRename } = renderNode({ type: 't' });
    const nameInput = screen.getByLabelText('node name');
    fireEvent.change(nameInput, { target: { value: 'renamed' } });
    fireEvent.blur(nameInput);
    expect(onRename).toHaveBeenCalledWith('renamed');
  });

  it('does not rename when the name is unchanged', () => {
    const { onRename } = renderNode({ type: 't' });
    fireEvent.blur(screen.getByLabelText('node name'));
    expect(onRename).not.toHaveBeenCalled();
  });

  it('warns when the type is not in the catalog', () => {
    renderNode({ type: 'made.up' });
    expect(screen.getByText('unknown type: made.up')).toBeDefined();
  });

  it('shows "required" under empty required fields', () => {
    // x and z empty, y filled -> two "required" helper texts.
    renderNode({ type: 'openFOAM.constant.g', Execution: { input_parameters: { x: '', y: 2, z: '' } } });
    expect(screen.getAllByText('required')).toHaveLength(2);
  });

  it('has no run outline before the node ran', () => {
    renderNode({ type: 'general.JinjaTransform' });
    expect(nodeBox().dataset.runStatus).toBe(NodeRunStatus.Pending);
    expect(getComputedStyle(frameBox()).borderWidth).toBe('1px');
  });

  it('outlines a finished node in green', () => {
    renderNode({ type: 'general.JinjaTransform' }, NodeRunStatus.Success);
    const style = getComputedStyle(frameBox());
    expect(style.borderWidth).toBe('10px');
    expect(style.borderColor).toBe('rgb(46, 125, 50)');
  });

  it('outlines a failed node in red', () => {
    renderNode({ type: 'general.JinjaTransform' }, NodeRunStatus.Failure);
    expect(getComputedStyle(frameBox()).borderColor).toBe('rgb(211, 47, 47)');
  });

  // The run outline matters more than the unknown-type warning.
  it('outlines a failed node in red even when its type is unknown', () => {
    renderNode({ type: 'made.up' }, NodeRunStatus.Failure);
    expect(getComputedStyle(frameBox()).borderColor).toBe('rgb(211, 47, 47)');
  });

  it('gives a running node a moving outline', () => {
    renderNode({ type: 'general.JinjaTransform' }, NodeRunStatus.Running);
    expect(nodeBox().dataset.runStatus).toBe(NodeRunStatus.Running);
    // jsdom does not compute pseudo-element styles, so read the emitted CSS.
    const css = Array.from(document.querySelectorAll('style')).map((el) => { return el.textContent; }).join('');
    expect(css).toContain('workflowNodeAnts');
  });

  // Regression for #990: the auto-reload re-renders the editor with fresh
  // (equal) objects every few seconds; the focused input must not remount and
  // lose focus while the user is typing.
  it('keeps input focus across a data reload (re-render with fresh objects)', () => {
    const build = () => (
      <WorkflowFlowNode
        data={{
          name: 'node1',
          node: { type: 'general.JinjaTransform', Execution: { input_parameters: { x: 'aaa' } } },
          catalog,
          onRename: vi.fn(),
          onChange: vi.fn(),
          onDelete: vi.fn(),
          onFieldContextMenu: vi.fn(),
          onFieldInlineEdit: vi.fn(),
          expanded: true,
        }}
        selected={false}
        {...({} as any)}
      />
    );
    const { rerender } = render(build());
    const input = screen.getByDisplayValue('aaa') as HTMLInputElement;
    input.focus();
    expect(document.activeElement).toBe(input);

    // A fresh but equal document arrives (as the periodic reload delivers).
    rerender(build());

    expect(document.activeElement).toBe(input);
    expect(screen.getByDisplayValue('aaa')).toBe(input);
  });

  it('names the parameters section "Parameters", with no type chip', () => {
    renderNode({ type: 'general.JinjaTransform', Execution: { input_parameters: { x: 'aaa' } } });
    expect(screen.getByText('Parameters')).toBeDefined();
    expect(screen.queryByText('input_parameters')).toBeNull();
    // Only the parameter row has a type chip now, not the title row.
    expect(screen.getAllByText('string')).toHaveLength(1);
    expect(screen.queryByText('object')).toBeNull();
  });

  it('shows only a summary while the pointer is away', () => {
    renderNode({ type: 'general.JinjaTransform', Execution: { input_parameters: { project_name: 'p1' } } }, undefined, false);
    expect(screen.getByText('node1')).toBeDefined();
    expect(screen.getByText('general.JinjaTransform')).toBeDefined();
    expect(screen.getByText('Project Name')).toBeDefined();
    // No editor: no name field, no type field, no value editors.
    expect(screen.queryByLabelText('node name')).toBeNull();
    expect(screen.queryByLabelText('type')).toBeNull();
    expect(screen.queryByDisplayValue('p1')).toBeNull();
  });

  it('shows the icons the canvas passed for the top-right corner', () => {
    const { onIconClick } = renderNode({ type: 't' });
    fireEvent.click(screen.getByLabelText('an icon'));
    expect(onIconClick).toHaveBeenCalled();
  });

  it('shows no icons while the editor is closed', () => {
    renderNode({ type: 't' }, undefined, false);
    expect(screen.queryByLabelText('an icon')).toBeNull();
  });

  it('lists every parameter in the summary, one per row', () => {
    renderNode({ type: 'openFOAM.constant.g', Execution: { input_parameters: { x: 1, y: 2 } } }, undefined, false);
    expect(screen.getByText('X')).toBeDefined();
    expect(screen.getByText('Y')).toBeDefined();
    // No values, so nothing to edit.
    expect(screen.queryByDisplayValue('1')).toBeNull();
  });

  it('lists every output in the summary, under a divider', () => {
    renderNode({ type: 'general.Out' }, undefined, false);
    expect(screen.getByText('result')).toBeDefined();
    expect(screen.getByText('log')).toBeDefined();
    expect(document.querySelector('hr')).not.toBeNull();
  });

  it('gives the small card a line dot per parameter and per output', () => {
    renderNode({ type: 'general.Out', Execution: { input_parameters: { x: 1 } } }, undefined, false);
    expect(document.querySelector('[data-handle-id="node1:in:x"]')).not.toBeNull();
    expect(document.querySelectorAll('[data-handle-id="node1:out:result"]')).toHaveLength(1);
    expect(document.querySelectorAll('[data-handle-id="node1:out:log"]')).toHaveLength(1);
  });

  it('keeps each line dot once while the editor is open over the card', () => {
    renderNode({ type: 'general.Out', Execution: { input_parameters: { x: 1 } } }, undefined, true);
    expect(document.querySelectorAll('[data-handle-id="node1:in:x"]')).toHaveLength(1);
    expect(document.querySelectorAll('[data-handle-id="node1:out:result"]')).toHaveLength(1);
  });

  it('shows no divider when the node has no outputs', () => {
    renderNode({ type: 'general.JinjaTransform' }, undefined, false);
    expect(document.querySelector('hr')).toBeNull();
  });

  // A pinned node holds its editor in its own box, so the canvas can lay the
  // others out around it; the summary card would only be a duplicate.
  it('drops the summary card when the editor takes the node space', () => {
    renderNode({ type: 'general.JinjaTransform', Execution: { input_parameters: { project_name: 'p1' } } }, undefined, true, true);
    expect(screen.getAllByText('Project Name')).toHaveLength(1);
    expect(screen.getByDisplayValue('p1')).toBeDefined();
  });

  it('draws a cyan silhouette around the hovered node', () => {
    renderNode({ type: 't' }, undefined, false, false, true);
    expect(getComputedStyle(nodeBox()).outline).toBe('1px solid #26c6da');
  });

  it('draws no silhouette when the pointer is elsewhere', () => {
    renderNode({ type: 't' }, undefined, false, false, false);
    expect(getComputedStyle(nodeBox()).outline).toBe('');
  });

  it('lists the nodes it requires in the open editor too', () => {
    renderNode({ type: 't', requires: 'nodeA' });
    expect(screen.getAllByText('depends on: nodeA').length).toBeGreaterThan(0);
  });

  it('lists the nodes it requires in the summary', () => {
    renderNode({ type: 't', requires: ['nodeA', 'nodeB'] }, undefined, false);
    expect(screen.getByText('depends on: nodeA, nodeB')).toBeDefined();
  });

  it('shows no requires line when the node requires nothing', () => {
    renderNode({ type: 't' }, undefined, false);
    expect(screen.queryByText(/^depends on:/)).toBeNull();
  });

  it('says so in the summary when the node has no type', () => {
    renderNode({ Execution: { input_parameters: {} } }, undefined, false);
    expect(screen.getByText('no type')).toBeDefined();
  });

  it('keeps its run outline while collapsed', () => {
    renderNode({ type: 'general.JinjaTransform' }, NodeRunStatus.Failure, false);
    expect(frameBox()).toBe(nodeBox());
    expect(getComputedStyle(nodeBox()).borderColor).toBe('rgb(211, 47, 47)');
  });

  it('moves the run outline onto the editor when it opens over the canvas', () => {
    renderNode({ type: 'general.JinjaTransform' }, NodeRunStatus.Failure, true);
    expect(frameBox()).not.toBe(nodeBox());
    expect(getComputedStyle(frameBox()).borderColor).toBe('rgb(211, 47, 47)');
    expect(getComputedStyle(nodeBox()).borderWidth).toBe('1px');
  });

  it('keeps the run outline on the node when the editor takes its space', () => {
    renderNode({ type: 'general.JinjaTransform' }, NodeRunStatus.Failure, true, true);
    expect(frameBox()).toBe(nodeBox());
    expect(getComputedStyle(nodeBox()).borderColor).toBe('rgb(211, 47, 47)');
  });

  it('outlines a stopped node in grey, not red', () => {
    renderNode({ type: 'general.JinjaTransform' }, NodeRunStatus.Stopped);
    expect(getComputedStyle(frameBox()).borderColor).toBe('rgb(158, 158, 158)');
  });

  it('shows a readable parameter name, and the hermes name while editing it', () => {
    renderNode({ type: 'general.JinjaTransform', Execution: { input_parameters: { project_name: 'p1' } } });
    // The summary card under the editor names the parameter too, so take the
    // editor's own row: the last one in the document.
    const names = screen.getAllByText('Project Name');
    expect(names.length).toBeGreaterThan(0);
    expect(screen.queryByText('project_name')).toBeNull();

    fireEvent.click(names[names.length - 1]);
    expect(screen.getByDisplayValue('project_name')).toBeDefined();
  });
});
