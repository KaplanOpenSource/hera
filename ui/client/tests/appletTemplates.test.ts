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
});
