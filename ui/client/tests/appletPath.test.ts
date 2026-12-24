// @vitest-environment node
import { describe, it, expect } from 'vitest';
import { appletPath } from '../src/shared/projectPath';

describe('appletPath', () => {
  it('builds the applet address of a plain project name', () => {
    expect(appletPath('MY_PROJECT', 'abc123')).toBe('/MY_PROJECT/applet/abc123');
  });

  it('encodes a project name that needs it', () => {
    expect(appletPath('my project/a&b', 'abc123')).toBe('/my%20project%2Fa%26b/applet/abc123');
  });

  it('encodes an applet name with spaces and signs', () => {
    expect(appletPath('P', 'My applet/a&b?#%')).toBe('/P/applet/My%20applet%2Fa%26b%3F%23%25');
  });
});
