// @vitest-environment node
import { describe, it, expect } from 'vitest';
import { parametersNodeNames } from '../src/components/applet/appletParams';
import { workflowTemplates } from '../src/components/workflow/workflowTemplates';

const templateNamed = (label: string) => {
  return workflowTemplates.find(template => template.label === label);
};

describe('applet templates', () => {
  it('loads the one step template with its Parameters node', () => {
    const template = templateNamed('Applet One Step');
    expect(template).toBeDefined();
    expect(parametersNodeNames(template!.block)).toEqual(['Parameters']);
  });

  it('loads the three steps template with both Parameters nodes', () => {
    const template = templateNamed('Applet Three Steps');
    expect(template).toBeDefined();
    expect(parametersNodeNames(template!.block)).toEqual(['Site', 'Run']);
  });

  // Hermes does not fill references inside a list, so each command is one text.
  it('writes every step command as one string', () => {
    const commands: unknown[] = [];
    for (const label of ['Applet One Step', 'Applet Three Steps']) {
      const nodes = Object.values(templateNamed(label)!.block.nodes ?? {});
      for (const node of nodes) {
        if (node.type === 'general.RunOsCommand') {
          commands.push(node.Execution?.input_parameters?.Command);
        }
      }
    }
    expect(commands).toHaveLength(4);
    for (const command of commands) {
      expect(typeof command).toBe('string');
    }
  });
});
