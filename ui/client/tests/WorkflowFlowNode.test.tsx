import { describe, it, expect, vi, afterEach } from 'vitest';
import { cleanup, fireEvent, render, screen } from '@testing-library/react';

// The helper also stubs ReactFlow, so it must be imported before the node.
import { catalog, renderNode } from './helpers/workflowFlowNode';
import { WorkflowFlowNode } from '../src/components/workflow/WorkflowFlowNode';

afterEach(() => cleanup());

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
