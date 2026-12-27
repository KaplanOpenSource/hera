import { describe, it, expect, vi, afterEach } from 'vitest';
import { cleanup, fireEvent, render, screen, within } from '@testing-library/react';
import { AppletParamsForm } from '../src/components/applet/AppletParamsForm';
import { WorkflowBlock, WorkflowDesc } from '../src/shared/types';

afterEach(() => cleanup());

const makeBlock = (): WorkflowBlock => {
  return {
    nodeList: ['Parameters', 'run', 'Mesh'],
    nodes: {
      Parameters: {
        type: 'general.Parameters',
        Execution: {
          input_parameters: {
            OFversion: 'of10',
            targetDirectory: '{#moduleName}',
            decomposeProcessors: 64,
            steady: false,
            extra: null,
          },
        },
      },
      run: { type: 'general.RunOsCommand', Execution: { input_parameters: { Command: 'ls' } } },
      Mesh: {
        type: 'general.Parameters',
        Execution: { input_parameters: { domain: { cells: [10, 20] } } },
      },
    },
  };
};

const renderForm = (desc: WorkflowDesc) => {
  const setDesc = vi.fn();
  const view = render(<AppletParamsForm desc={desc} setDesc={setDesc} />);
  return { setDesc, container: view.container };
};

// The input of the field with this label, inside the section of this node.
const inputOf = (nodeName: string, label: string): HTMLInputElement => {
  const section = screen.getByRole('region', { name: nodeName });
  const row = within(section).getByRole('group', { name: label });
  return row.querySelector('input') as HTMLInputElement;
};

const paramsOf = (desc: WorkflowDesc, nodeName: string) => {
  return (desc.workflow as WorkflowBlock).nodes![nodeName].Execution!.input_parameters!;
};

describe('AppletParamsForm', () => {
  it('shows one titled section per Parameters node, in nodeList order', () => {
    renderForm({ workflow: makeBlock() });
    const titles = screen.getAllByRole('heading').map(el => el.textContent);
    expect(titles).toEqual(['Parameters', 'Mesh']);
    expect(screen.queryByText('Command')).toBeNull();
  });

  it('shows each value with a readable label, in stored order', () => {
    renderForm({ workflow: makeBlock() });
    const section = screen.getByRole('region', { name: 'Parameters' });
    const labels = within(section).getAllByRole('group').map(el => el.getAttribute('aria-label'));
    expect(labels).toEqual(['O Fversion', 'Target Directory', 'Decompose Processors', 'Steady', 'Extra']);
    expect(inputOf('Parameters', 'O Fversion').value).toBe('of10');
    expect(inputOf('Parameters', 'Decompose Processors').value).toBe('64');
  });

  it('sends the new desc when a text value is edited', () => {
    const { setDesc } = renderForm({ workflow: makeBlock() });
    fireEvent.change(inputOf('Parameters', 'O Fversion'), { target: { value: 'of11' } });
    expect(setDesc).toHaveBeenCalledTimes(1);
    const updated = setDesc.mock.calls[0][0] as WorkflowDesc;
    expect(paramsOf(updated, 'Parameters').OFversion).toBe('of11');
    expect(paramsOf(updated, 'Parameters').decomposeProcessors).toBe(64);
    expect(updated.parameters!.Parameters.OFversion).toBe('of11');
  });

  it('keeps a number a number when it is edited', () => {
    const { setDesc } = renderForm({ workflow: makeBlock() });
    fireEvent.change(inputOf('Parameters', 'Decompose Processors'), { target: { value: '8' } });
    const updated = setDesc.mock.calls[0][0] as WorkflowDesc;
    expect(paramsOf(updated, 'Parameters').decomposeProcessors).toBe(8);
  });

  it('flips a true/false value with its switch', () => {
    const { setDesc } = renderForm({ workflow: makeBlock() });
    const input = inputOf('Parameters', 'Steady');
    expect(input.checked).toBe(false);
    fireEvent.click(input);
    const updated = setDesc.mock.calls[0][0] as WorkflowDesc;
    expect(paramsOf(updated, 'Parameters').steady).toBe(true);
  });

  it('edits a value nested in an object and a list', () => {
    const { setDesc } = renderForm({ workflow: makeBlock() });
    fireEvent.change(inputOf('Mesh', 'Domain / Cells / 1'), { target: { value: '99' } });
    const updated = setDesc.mock.calls[0][0] as WorkflowDesc;
    expect(paramsOf(updated, 'Mesh')).toEqual({ domain: { cells: [10, 99] } });
    expect(paramsOf(updated, 'Parameters')).toEqual(paramsOf({ workflow: makeBlock() }, 'Parameters'));
  });

  it('keeps the { workflow } wrapping when a value is edited', () => {
    const { setDesc } = renderForm({ workflow: { workflow: makeBlock() } });
    fireEvent.change(inputOf('Parameters', 'O Fversion'), { target: { value: 'of11' } });
    const updated = setDesc.mock.calls[0][0] as WorkflowDesc;
    const wrapped = updated.workflow as { workflow: WorkflowBlock };
    expect(wrapped.workflow.nodes!.Parameters.Execution!.input_parameters!.OFversion).toBe('of11');
  });

  it('shows a reference as a disabled field with its text', () => {
    renderForm({ workflow: makeBlock() });
    const input = inputOf('Parameters', 'Target Directory');
    expect(input.value).toBe('{#moduleName}');
    expect(input.disabled).toBe(true);
    expect(inputOf('Parameters', 'O Fversion').disabled).toBe(false);
  });

  it('shows a null value as a disabled field', () => {
    renderForm({ workflow: makeBlock() });
    const input = inputOf('Parameters', 'Extra');
    expect(input.value).toBe('null');
    expect(input.disabled).toBe(true);
  });

  it('renders nothing when there is no Parameters node', () => {
    const block = { nodeList: ['run'], nodes: { run: makeBlock().nodes!.run } };
    const { container } = renderForm({ workflow: block });
    expect(container.innerHTML).toBe('');
  });

  it('renders nothing when the desc has no workflow', () => {
    const { container } = renderForm({});
    expect(container.innerHTML).toBe('');
  });
});
